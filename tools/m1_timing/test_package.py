"""Small behavioral tests: controller wrappers, summary integrity, missing-rank rejection."""
import ast,json,os,subprocess,sys,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
W=HERE.parents[1]
def main():
 with tempfile.TemporaryDirectory() as tmp:
  root=Path(tmp)
  # Execute only the timing helper, without importing Pyre.
  tree=ast.parse((W/'CitcomS/Controller.py').read_text());node=next(n for n in tree.body if isinstance(n,ast.ClassDef) and n.name=='_M1Timing');ns={}
  exec(compile(ast.Module(body=[node],type_ignores=[]),'Controller.py','exec'),ns)
  class Box:pass
  solver=Box();solver.communicator=Box();solver.communicator.rank=0;solver.step=1;solver.inventory=Box();solver.inventory.visc=Box();solver.inventory.bc=Box();calls=[]
  names=['stableTimestep','advectTemperature','advectTracers','solveVelocities','save','save_profiles','save_q_CBF','checkpoint']
  def stub(*args,**kwargs):calls.append(1);return 42
  for n in names:setattr(solver,n,stub)
  solver.inventory.visc.updateMaterial=stub;solver.inventory.bc.updatePlateVelocity=stub
  os.environ['PICES_TIMING']='1';os.environ['PICES_TIMING_DIR']=str(root)
  timer=ns['_M1Timing'](solver);timer.begin()
  for n in names:assert getattr(solver,n)()==42
  solver.inventory.visc.updateMaterial();solver.inventory.bc.updatePlateVelocity();timer.end()
  record=json.loads((root/'python_rank_0000.jsonl').read_text());assert len(calls)==10 and len(record['stages'])==10
  assert sum(record['stages'].values())<=record['total']+1e-8
  # Complete two-rank synthetic experiment, then deliberately remove one record.
  exp=root/'experiment';exp.mkdir();(exp/'experiment.json').write_text(json.dumps(dict(ranks=2,step=0,stop_step=2,warmup=0)))
  for case in ['control','diagnostic']:
   (exp/case/'DATA/0').mkdir(parents=True);(exp/case/'exit_code.txt').write_text('0\n');(exp/case/'DATA/0/global.time').write_text('1 .1 .1 10 10\n2 .2 .1 20 10\n')
   for rank in range(2):
    d=exp/case/'DATA'/str(rank);d.mkdir(exist_ok=True);(d/('global.chkpt.%d.2'%rank)).write_bytes(b'identical state')
  folder=exp/'diagnostic/timing';folder.mkdir()
  for rank in range(2):
   py=[];cc=[];heat=[]
   for step in [1,2]:
    py.append(dict(step=step,rank=rank,total=10+rank,stages=dict(advectTemperature=5,solveVelocities=4)))
    cc.append(dict(step=step,rank=rank,substeps=1,timers=dict(pices_advance=dict(inclusive=5,exclusive=2,calls=1),assemble=dict(inclusive=3,exclusive=3,calls=2))))
    heat.append(dict(step=step,rank=rank,attempt=0,remaining=1e-7,ds=1e-7,dt_heat=1,maxrate_global=1,maxrate_local=1,rate_node=1,capacity_ratio_local=0,k_ratio_local=0,phase_ratio_local=0,invalid_local=0,accepted=1))
   for stem,rows in [('python',py),('c',cc),('heat',heat)]:
    (folder/('%s_rank_%04d.jsonl'%(stem,rank))).write_text(''.join(json.dumps(r)+'\n' for r in rows))
  subprocess.run([sys.executable,str(HERE/'summarize.py'),str(exp)],check=True,stdout=subprocess.DEVNULL)
  summary=json.loads((exp/'summary.json').read_text());assert summary['status']=='PASS' and summary['total_critical_rank']['mean']==11
  (folder/'python_rank_0001.jsonl').write_text('')
  r=subprocess.run([sys.executable,str(HERE/'summarize.py'),str(exp)],capture_output=True,text=True);assert r.returncode!=0 and 'Missing sampled steps' in r.stderr
 print('PASS: Python wrappers preserve calls/returns; critical-rank aggregation; state comparison; missing-rank rejection')
if __name__=='__main__':main()
