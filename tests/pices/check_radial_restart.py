"""Two radial partitions: accepted-state restart must reproduce the next step."""
import argparse, json, os, re, shutil, subprocess
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('build', type=Path);p.add_argument('runs', type=Path)
p.add_argument('--output', type=Path, required=True)
a=p.parse_args();root=a.output.resolve();root.mkdir()
src=a.runs/'pices_p8c'
for case in ('continuous','restart'):
    d=root/case;d.mkdir();(d/'DATA').mkdir()
    text=(src/'continuous.cfg').read_text()
    values=dict(nprocz=2,mgunitz=1,maxstep=2,maxtotstep=3,checkpointFrequency=1)
    if case=='restart':
        values.update(restart='on',solution_cycles_init=1,datadir_old='../continuous/DATA/%RANK',datafile_old='PICES_P8c')
    for key,value in values.items():
        line=key+'='+str(value)
        if re.search('^'+key+'=',text,re.M):text=re.sub('^'+key+'=.*$',line,text,flags=re.M)
        else:text+='\n'+line+'\n'
    (d/'case.cfg').write_text(text);shutil.copy(src/'refstate.txt',d)
    shutil.copytree(src/'forcing',d/'forcing',ignore=shutil.ignore_patterns('._*'))
    with (d/'stdout').open('w') as out,(d/'stderr').open('w') as err:
        rc=subprocess.run([os.environ.get('MPIEXEC','/usr/local/bin/mpiexec'),'--oversubscribe','-n','24',str(a.build.resolve()/'CitcomSFull'),'case.cfg'],cwd=d,stdout=out,stderr=err,timeout=1800).returncode
    assert rc in (0,8),(case,rc,(d/'stderr').read_text()[-2000:])
    for rank in range(24):
        assert 'PICES_STEP step=2 ' in (d/f'DATA/{rank}/log').read_text()
    print(case+' passed',flush=True)
for rank in range(24):
    stem=f'DATA/{rank}/PICES_P8c.chkpt.{rank}.2'
    for suffix in ('','.pices.state'):
        assert (root/'continuous'/(stem+suffix)).read_bytes()==(root/'restart'/(stem+suffix)).read_bytes(),(rank,suffix)
(root/'summary.json').write_text(json.dumps(dict(status='PASS',ranks=24,nprocz=2,accepted_payloads_exact=48),indent=2)+'\n')
print('PASS: 48 accepted checkpoint payloads identical')
