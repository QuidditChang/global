#!/usr/bin/env python3
"""Isolated, unchanged-physics thermal replay from original Vis7 checkpoints."""
import argparse, json, os, re, shlex, shutil, socket, subprocess, sys, signal, time
from pathlib import Path
import restart_helpers as restart
BASE = '59ba6085241cd28a8f5e8bb016474e7761b7a118'
HERE = Path(__file__).resolve().parent
restart.SOURCES = {BASE}

def physical_cpus():
    """One allowed hardware thread per physical core; never count SMT twice."""
    cores = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path('/sys/devices/system/cpu/cpu%d/topology' % cpu)
        key = ((topology / 'physical_package_id').read_text().strip(),
               (topology / 'core_id').read_text().strip())
        cores.setdefault(key, cpu)
    cpus = sorted(cores.values())
    if len(cpus) < 40:
        raise RuntimeError('Need 40 allowed physical cores per node, found %d' % len(cpus))
    return cpus[:40]


def allocation(value, local_host):
    fields = value.split()
    if len(fields) != 20:
        raise ValueError('Require LSB_MCPU_HOSTS containing exactly 10 hosts')
    hosts = []
    for host, count in zip(fields[::2], fields[1::2]):
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', host) or int(count) != 40:
            raise ValueError('Require ten 40-slot hosts: ' + value)
        hosts.append(host)
    if len(set(h.split('.')[0] for h in hosts)) != 10:
        raise ValueError('Duplicate allocation hosts')
    local = [h for h in hosts if h.split('.')[0] == local_host.split('.')[0]]
    if len(local) != 1:
        raise ValueError('LSF shell must run on an allocated host')
    # Reserve the last 16 physical cores on the batch-shell host.
    return local + [h for h in hosts if h != local[0]]



def rank_main(a):
    spec=json.loads(a.spec.read_text());c=spec['contexts'][a.context]
    if socket.gethostname().split('.')[0]!=c['host'].split('.')[0]:raise ValueError('MPI host mismatch')
    rank=int(os.environ['PMI_RANK']);local=rank-c['start']
    if not 0<=local<c['count']:raise ValueError('MPI rank mapping mismatch')
    os.sched_setaffinity(0,{physical_cpus()[local]})
    env=os.environ.copy()
    for key in list(env):
        if key.startswith(('PICES_','CITCOMS_')) or key in ('PYTHONHOME','PYTHONPATH'):env.pop(key)
    env.update(PICES_THERMAL_AUDIT=str(spec['audit']),PICES_RESTART_SOURCE_COMMIT=BASE,
        PYTHONHOME=spec['pythonhome'],PYTHONPATH=spec['pyre'],OMP_NUM_THREADS='1',
        OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',I_MPI_PIN='0',
        PATH=spec['pythonhome']+'/bin:'+spec['path'],LD_LIBRARY_PATH=spec['ld'])
    exe=spec['install']+'/bin/mpipycitcoms'
    cmd=[exe,'--pyre-start',spec['pyre'],'pythia','mpi:mpistart','CitcomS.SimpleApp:SimpleApp',
         spec['root']+'/input.cfg','--nodes=384','--macros.nodes=384',
         '--macros.job.id='+os.environ['LSB_JOBID'],'--macros.job.name=thermal_audit']
    os.chdir(spec['root']);os.execve(exe,cmd,env)

def prepare(source,root,step,count):
    text=(source/'input.cfg').read_text();cfg=restart.config(source/'input.cfg')
    mesh='CitcomS.solver.mesher';ranks=cfg.getint(mesh,'nproc_surf',fallback=12)
    for k in ('nprocx','nprocy','nprocz'):ranks*=cfg.getint(mesh,k)
    if ranks!=384:raise ValueError('Require original 384-rank partition')
    if count<5 or count>200:raise ValueError('Diagnostic length must be 5..200 steps')
    if cfg.get('CitcomS.solver.tsolver','pices_projection')!='lumped':raise ValueError('Require original lumped projection')
    schema=6 if cfg.getfloat('CitcomS.solver','RH',fallback=1)!=1 else 5
    step,_,commit=restart.select(source,384,step,expected_schema=schema)
    if root.exists():raise ValueError('Destination already exists: '+str(root))
    root.mkdir(parents=True)
    for name,n in [('control',5),('diagnostic',count)]:
        template=root/(name+'.template.cfg')
        template.write_text(restart.rewrite(text,{('CitcomS','steps'):step+n,('CitcomS.job','walltime'):'3 *hour'}))
        restart.prepare(source,root/name,template,ranks=384,step=step,expected_schema=schema)
        manifest=root/name/'restart_manifest.json';record=json.loads(manifest.read_text());record.update(operator_transition='none_diagnostics_only',timestep_transition='none');manifest.write_text(json.dumps(record,indent=2))
        target=root/name/'input.cfg';updated=target.read_text()
        for key,value in [('monitoringFrequency','1000000000'),('checkpointFrequency','1000000000'),('profileMonitoringFrequency','1'),('monitoringFrequency_CBF','1')]:
            updated,n=re.subn(r'(?m)^(\s*'+key+r'\s*=).*$',lambda m:m[1]+' '+value,updated)
            if n!=1:raise ValueError('Missing/duplicate controller option '+key)
        target.write_text(updated)
    plan=dict(source=str(source),restart_step=step,source_commit=commit,ranks=384,
              diagnostic_steps=count,control_steps=5,physics_changes=False,source_modified=False)
    (root/'plan.json').write_text(json.dumps(plan,indent=2))
    return plan

def run_case(root,case,install,eggs,args,hosts):
    folder=root/case;contexts=[];start=0
    for i,h in enumerate(hosts):
        n=24 if i==0 else 40;contexts.append(dict(host=h,count=n,start=start));start+=n
    site=install/'lib/python2.6/site-packages'
    pyre=':'.join([str(site),args.pythonhome+'/lib/python2.6/site-packages']+eggs+[str(p) for p in site.glob('*.egg')])
    spec=dict(root=str(folder),contexts=contexts,install=str(install),pyre=pyre,pythonhome=args.pythonhome,
              path=os.environ['CITCOMS_SOLVER_PATH'],ld=str(install/'lib')+':'+os.environ['CITCOMS_SOLVER_LD_LIBRARY_PATH'],audit=int(case=='diagnostic'))
    sf=folder/'launch.json';sf.write_text(json.dumps(spec,indent=2))
    cf=folder/'mpi.conf'
    cf.write_text('\n'.join(' '.join(shlex.quote(x) for x in ['-host',c['host'],'-n',str(c['count']),sys.executable,str(root/'driver/run.py'),'rank','--spec',str(sf),'--context',str(i)]) for i,c in enumerate(contexts))+'\n')
    with (folder/'solver.stdout').open('w') as out,(folder/'solver.stderr').open('w') as err:
        proc=subprocess.Popen([args.mpiexec,'-genv','I_MPI_PIN','0','-configfile',str(cf)],stdout=out,stderr=err,start_new_session=True)
        def interrupted(sig,frame):
            os.killpg(proc.pid,signal.SIGTERM)
            raise SystemExit(128+sig)
        old={s:signal.signal(s,interrupted) for s in (signal.SIGINT,signal.SIGTERM)}
        try:rc=proc.wait()
        finally:
            try:os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            for s,h in old.items():signal.signal(s,h)
    if rc:raise RuntimeError(case+' solver failed with '+str(rc))

def main():
    if len(sys.argv)>1 and sys.argv[1]=='rank':
        p=argparse.ArgumentParser();p.add_argument('--spec',type=Path,required=True);p.add_argument('--context',type=int,required=True)
        return rank_main(p.parse_args(sys.argv[2:]))
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--root',type=Path)
    p.add_argument('--step',type=int);p.add_argument('--steps',type=int,default=50);p.add_argument('--code',type=Path,required=True)
    p.add_argument('--mpiexec',default='mpiexec.hydra');p.add_argument('--pythonhome',default='/work/ess-zhangkd/CitcomS/vendor/python2.6.9')
    a=p.parse_args();source=a.source.resolve(strict=True);code=a.code.resolve(strict=True)
    if (source/'solver_commit.txt').read_text().strip()!=BASE:raise ValueError('Unexpected original solver version')
    if (source/'runtime_source_diff.txt').read_text().strip():raise ValueError('Original runtime had local source edits')
    commit=subprocess.check_output(['git','-C',str(code),'rev-parse','HEAD'],text=True).strip()
    if (code/'pices-p0-build.commit').read_text().strip()!=commit:raise ValueError('Build stamp mismatch')
    subprocess.run(['git','-C',str(code),'merge-base','--is-ancestor',BASE,commit],check=True)
    changed=subprocess.check_output(['git','-C',str(code),'diff','--name-only',BASE,commit],text=True).splitlines()
    allowed={'lib/Pices.c','lib/Pices_checkpoint.c','lib/Pices_thermal_audit.h'}
    if any(f not in allowed and not f.startswith('tools/thermal_audit/') for f in changed):raise ValueError('Unexpected changes outside diagnostic scope')
    subprocess.run(['git','-C',str(code),'diff','--exit-code','HEAD','--','lib','CitcomS','bin','module',':(exclude,glob)**/Makefile.in'],check=True)
    hosts=allocation(os.environ['LSB_MCPU_HOSTS'],socket.gethostname())
    root=a.root.absolute() if a.root else source.with_name(source.name+'_THERMAL_DIAG')
    plan=prepare(source,root,a.step,a.steps)
    shutil.copytree(HERE,root/'driver',ignore=shutil.ignore_patterns('__pycache__','._*'))
    runtime=root/'Runtime';shutil.copytree(code/'install',runtime/'install',ignore=shutil.ignore_patterns('*.pyc','*.pyo','._*'))
    eggs=[]
    for parent in [code/'install/python',code/'python']:
        for src in sorted(parent.glob('*.egg')):
            dst=runtime/'eggs'/str(len(eggs))/src.name;dst.parent.mkdir(parents=True)
            if src.is_dir():shutil.copytree(src,dst)
            else:shutil.copy2(src,dst)
            eggs.append(str(dst))
    if (code/'pices-p0-build.commit').read_text().strip()!=commit:raise ValueError('Build changed during snapshot')
    (root/'solver_commit.txt').write_text(commit+'\n')
    print('THERMAL_DIAG_ROOT='+str(root),flush=True)
    try:
        for case in ('control','diagnostic'):run_case(root,case,runtime/'install',eggs,a,hosts)
        result=subprocess.call([sys.executable,str(root/'driver/report.py'),str(root)])
    except Exception as exc:
        (root/'result.json').write_text(json.dumps(dict(status='failed',error=str(exc)),indent=2));raise
    return result
if __name__=='__main__':sys.exit(main())
