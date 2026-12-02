#!/usr/bin/env python3
"""Same 24+9*40 rank binding as M1; the 16 reserved cores stay idle."""
import argparse,json,os,shlex,socket,subprocess,sys
from pathlib import Path

def cpus():
 cores={}
 for cpu in sorted(os.sched_getaffinity(0)):
  p=Path('/sys/devices/system/cpu/cpu%d/topology'%cpu)
  cores.setdefault(((p/'physical_package_id').read_text(),(p/'core_id').read_text()),cpu)
 values=sorted(cores.values())
 if len(values)<40:raise RuntimeError('Need 40 allowed physical cores per host')
 return values[:40]

def rank(spec,idx):
 s=json.loads(spec.read_text());ctx=s['contexts'][idx];r=int(os.environ['PMI_RANK']);local=r-ctx['start']
 if socket.gethostname().split('.')[0]!=ctx['host'].split('.')[0] or not 0<=local<ctx['count']:raise RuntimeError('Unexpected MPI rank/host layout')
 os.sched_setaffinity(0,{cpus()[local]});root=Path(s['root'])
 (root/'affinity'/('rank_%04d.json'%r)).write_text(json.dumps(dict(rank=r,host=socket.gethostname(),cpus=sorted(os.sched_getaffinity(0)))))
 env=os.environ.copy()
 for key in list(env):
  if key.startswith('PICES_') or key in ('CITCOMS_STORAGE_CONTROL','CITCOMS_OUTPUT_READY_DIR'):env.pop(key)
 env.update(PYTHONHOME=s['pythonhome'],PYTHONPATH=s['pyre_start'],PICES_RESTART_SOURCE_COMMIT='59ba6085241cd28a8f5e8bb016474e7761b7a118',PICES_COVERAGE_STATS='1',PICES_TIMING=s['timing'],PICES_TIMING_DIR=str(root/'timing'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',I_MPI_PIN='0')
 env['PATH']=s['pythonhome']+'/bin:'+env['PATH']
 env['LD_LIBRARY_PATH']=s['install']+'/lib:'+env.get('LD_LIBRARY_PATH','')
 exe=s['install']+'/bin/mpipycitcoms'
 cmd=[exe,'--pyre-start',s['pyre_start'],'pythia','mpi:mpistart','CitcomS.SimpleApp:SimpleApp',str(root/'input.cfg'),'--nodes=384','--macros.nodes=384','--macros.job.id='+os.environ.get('LSB_JOBID','timing'),'--macros.job.name='+root.name]
 os.chdir(root);os.execve(exe,cmd,env)

def main():
 p=argparse.ArgumentParser();sub=p.add_subparsers(dest='mode',required=True)
 r=sub.add_parser('rank');r.add_argument('spec',type=Path);r.add_argument('context',type=int)
 l=sub.add_parser('run');l.add_argument('--root',type=Path,required=True);l.add_argument('--install',type=Path,required=True);l.add_argument('--source',type=Path,required=True);l.add_argument('--mpiexec',required=True);l.add_argument('--timing',choices=['0','1'],required=True);l.add_argument('--pythonhome',default='/work/ess-zhangkd/CitcomS/vendor/python2.6.9')
 a=p.parse_args()
 if a.mode=='rank':return rank(a.spec,a.context)
 fields=os.environ['LSB_MCPU_HOSTS'].split();hosts=fields[::2];slots=list(map(int,fields[1::2]));local=socket.gethostname().split('.')[0]
 if len(fields)!=20 or slots!=[40]*10 or len(set(h.split('.')[0] for h in hosts))!=10:raise RuntimeError('Expected ten exclusive 40-core nodes')
 front=[h for h in hosts if h.split('.')[0]==local]
 if len(front)!=1:raise RuntimeError('Batch shell is not on allocation')
 hosts=front+[h for h in hosts if h!=front[0]];contexts=[];start=0
 for i,h in enumerate(hosts):
  count=24 if i==0 else 40;contexts.append(dict(host=h,count=count,start=start));start+=count
 site=a.install/'lib/python2.6/site-packages'
 # The source runtime is only READ for Pyre/merlin dependencies; all CitcomS modules come from the isolated install.
 eggs=[x for x in (a.source/'Runtime/eggs.path').read_text().strip().split(':') if x]
 if any(not Path(x).exists() for x in eggs):raise RuntimeError('Source runtime dependency path missing')
 pyre=':'.join([str(site),a.pythonhome+'/lib/python2.6/site-packages']+eggs+[str(x) for x in site.glob('*.egg')])
 spec=dict(root=str(a.root.resolve()),install=str(a.install.resolve()),pythonhome=a.pythonhome,pyre_start=pyre,contexts=contexts,timing=a.timing)
 control=a.root/'launch.json';control.write_text(json.dumps(spec,indent=2));conf=a.root/'mpi.conf'
 conf.write_text(''.join(' '.join(shlex.quote(x) for x in ['-host',c['host'],'-n',str(c['count']),sys.executable,str(Path(__file__).resolve()),'rank',str(control.resolve()),str(i)])+'\n' for i,c in enumerate(contexts)))
 with (a.root/'solver.stdout').open('w') as out,(a.root/'solver.stderr').open('w') as err:
  result=subprocess.run([a.mpiexec,'-genv','I_MPI_PIN','0','-configfile',str(conf.resolve())],stdout=out,stderr=err)
 (a.root/'exit_code.txt').write_text(str(result.returncode)+'\n')
 if result.returncode:raise SystemExit(result.returncode)
if __name__=='__main__':main()
