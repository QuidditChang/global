"""Compile the production diagnostics and check analytic MPI integrals."""
import argparse,os,re,shutil,subprocess,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
p=argparse.ArgumentParser();p.add_argument('--mpi',default='/usr/local/opt/open-mpi/bin/mpiexec');a=p.parse_args()
cc=shutil.which('mpicc')
if not cc:raise RuntimeError('mpicc required')
for f in ['Pices.c','Pices_checkpoint.c']:
 subprocess.run([cc,'-std=gnu99','-Wno-implicit-function-declaration','-fsyntax-only','-I'+str(ROOT/'lib'),str(ROOT/'lib'/f)],check=True)
with tempfile.TemporaryDirectory() as td:
 exe=Path(td)/'kernel';subprocess.run([cc,'-std=gnu99','-I'+str(ROOT/'lib'),str(HERE/'check_kernel.c'),'-lm','-o',str(exe)],check=True)
 for ranks in [1,2]:
  output=subprocess.check_output([a.mpi,'-n',str(ranks),str(exe)],text=True)
  lines=output.splitlines();stage=next(x for x in lines if x.startswith('THERMAL_AUDIT_STAGE'))
  values=dict(re.findall(r'(\w+)=([^\s]+)',stage))
  for b,v in enumerate([.95,.775,.6]):assert abs(float(values['energy%d_nd'%b])-v*ranks)<1e-12
  for line in lines:
   if line.startswith('THERMAL_AUDIT_FLUX'):
    v=dict(re.findall(r'(\w+)=([^\s]+)',line));r=.9 if v['interface']=='0' else .65
    for key,expected in [('area_nd',ranks),('volume_out_nd',2*ranks),('advective_T_nd',12*r*ranks),('conductive_deeper_nd',-4*ranks),('conductive_shallower_nd',-4*ranks)]:assert abs(float(v[key])-expected)<1e-11,(key,v[key],expected)
  assert 'TEST_UNCHANGED' in output
  print('PASS analytic diagnostics, unchanged field, MPI ranks='+str(ranks))
subprocess.run(['bash','-n',str(HERE/'submit.lsf')],check=True)
subprocess.run([os.sys.executable,'-m','unittest','discover','-s',str(HERE),'-p','test_workflow.py'],check=True)
print('LOCAL_CHECK_PASS: diagnostic kernel and preparation; full 384-rank checkpoint replay remains an HPC check.')
