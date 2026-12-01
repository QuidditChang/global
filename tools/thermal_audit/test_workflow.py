import hashlib,json,tempfile,unittest
from pathlib import Path
import run,report
class RestartTests(unittest.TestCase):
 def make_source(self,base):
  source=base/'original';source.mkdir()
  source.joinpath('input.cfg').write_text('''[CitcomS]
steps=50000
[CitcomS.job]
name=original
walltime=720 *hour
[CitcomS.controller]
monitoringFrequency=50
profileMonitoringFrequency=50
checkpointFrequency=50
monitoringFrequency_CBF=1
[CitcomS.solver]
datadir=DATA/%RANK
datadir_old=DATA/%RANK
RH=1
[CitcomS.solver.mesher]
nproc_surf=12
nprocx=2
nprocy=2
nprocz=8
coor_file=mesh.dat
[CitcomS.solver.param]
refstate_file=ref.dat
[CitcomS.solver.tsolver]
pices_projection=lumped
pices_cfl=0.5
[CitcomS.solver.ic]
restart=off
zero_elapsed_time=on
solution_cycles_init=0
''')
  for f in ['mesh.dat','ref.dat','Inca_plateau_15Ma_v5.xy','Nazca_ridge_15Ma_v2.xy','Juan_Fernandez_Ridge_15Ma_v2.xy']:source.joinpath(f).write_text('unchanged physical input\n')
  hashes=[];manifests=[]
  for r in range(384):
   folder=source/'DATA'/str(r);folder.mkdir(parents=True);folder.joinpath('global.coord.%d'%r).write_bytes(b'coords')
   stem=folder/('global.chkpt.%d.100'%r);stem.write_bytes(b'payload')
   meta=dict(magic='CITCOMS_EBA_PICES',schema=5,rank=r,step=100,mpi_size=384,phase='accepted',solver_commit=run.BASE,time=.1,dt=.001,total_timesteps=100)
   raw=json.dumps(meta).encode();Path(str(stem)+'.pices.json').write_bytes(raw);hashes.append(hashlib.sha256(raw).hexdigest().encode()+b'\0')
   Path(str(stem)+'.pices.state').write_bytes(b'state');manifests.append(Path(str(stem)+'.pices.manifest'))
  digest=hashlib.sha256(b''.join(hashes)).hexdigest()
  for p in manifests:p.write_text(json.dumps(dict(magic='CITCOMS_EBA_PICES_COMPLETE',schema=1,mpi_size=384,metadata_set_sha256=digest)))
  return source
 def test_isolated_prepare_and_reject_reuse(self):
  with tempfile.TemporaryDirectory() as td:
   base=Path(td);source=self.make_source(base);before={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in source.rglob('*') if p.is_file()}
   root=base/'diagnostic';plan=run.prepare(source,root,None,50)
   self.assertEqual(plan['restart_step'],100)
   for name,stop in [('control',105),('diagnostic',150)]:
    cfg=run.restart.config(root/name/'input.cfg');self.assertEqual(cfg.getint('CitcomS','steps'),stop)
    self.assertEqual(cfg.get('CitcomS.solver.tsolver','pices_cfl'),'0.5')
    self.assertEqual(cfg.get('CitcomS.solver.ic','zero_elapsed_time'),'off')
    self.assertEqual(cfg.getint('CitcomS.controller','profileMonitoringFrequency'),1)
    self.assertIn('monitoringFrequency', (root/name/'input.cfg').read_text())
    self.assertEqual((root/name/'Restart/0/global.chkpt.0.100').stat().st_ino,(source/'DATA/0/global.chkpt.0.100').stat().st_ino)
   after={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in source.rglob('*') if p.is_file()};self.assertEqual(before,after)
   with self.assertRaises(ValueError):run.prepare(source,root,100,50)
   f=source/'DATA/383/global.chkpt.383.100.pices.json';m=json.loads(f.read_text());m['rank']=0;f.write_text(json.dumps(m))
   with self.assertRaisesRegex(ValueError,'Invalid checkpoint identity'):run.prepare(source,base/'invalid',100,50)
 def test_incomplete_checkpoint_rejected(self):
  with tempfile.TemporaryDirectory() as td:
   b=Path(td);s=self.make_source(b);(s/'DATA/17/global.chkpt.17.100.pices.state').unlink()
   with self.assertRaisesRegex(ValueError,'Incomplete checkpoint'):run.prepare(s,b/'out',100,50)
   self.assertFalse((b/'out').exists())
class ReportTests(unittest.TestCase):
 def test_complete_report_and_changed_replay_rejected(self):
  with tempfile.TemporaryDirectory() as td:
   r=Path(td);(r/'plan.json').write_text(json.dumps(dict(restart_step=100,diagnostic_steps=5)))
   common=[];extra=['THERMAL_AUDIT_INTERFACE id=0 actual_km=660 radius_nd=.9','THERMAL_AUDIT_INTERFACE id=1 actual_km=2200 radius_nd=.65']
   for step in range(101,106):
    v=dict(step=step,dt_nd=.001,time_nd=step*.001,energy_before_nd=.6,energy_after_nd=.6,energy_scale_J=1e30,closure_residual_nd=0,internal_input_nd=0,viscous_input_nd=0,adiabatic_sink_nd=0,phase_sink_nd=0,ta_storage_nd=0)
    common.append('PICES_DIAGNOSTICS '+' '.join('%s=%s'%kv for kv in v.items()))
    for stage in ['before_transport','after_remap','after_preheat_ta','accepted']:extra.append('THERMAL_AUDIT_STAGE step=%d stage=%s energy0_nd=.1 energy1_nd=.2 energy2_nd=.3'%(step,stage))
    for b in range(3):extra.append('THERMAL_AUDIT_SOURCE step=%d band=%d internal_nd=0 viscous_nd=0 adiabatic_sink_nd=0 phase_sink_nd=0 ta_nd=0'%(step,b))
    for j in range(2):extra.append('THERMAL_AUDIT_FLUX step=%d interface=%d area_nd=1 advective_T_nd=0 conductive_deeper_nd=0 conductive_shallower_nd=0'%(step,j))
   for case in ['control','diagnostic']:
    folder=r/case/'DATA/0';folder.mkdir(parents=True);(folder/'global.log').write_text('\n'.join(common+(extra if case=='diagnostic' else [])))
   self.assertEqual(report.audit(r),0)
   self.assertGreater((r/'thermal_diagnostic.png').stat().st_size,1000)
   path=r/'diagnostic/DATA/0/global.log';path.write_text(path.read_text().replace('energy_after_nd=0.6','energy_after_nd=0.7',1))
   self.assertEqual(report.audit(r),1)
 def test_missing_steps_fail(self):
  with tempfile.TemporaryDirectory() as td:
   r=Path(td);(r/'plan.json').write_text(json.dumps(dict(restart_step=100,diagnostic_steps=50)))
   for c in ['control','diagnostic']:
    p=r/c/'DATA/0';p.mkdir(parents=True);(p/'global.log').write_text('')
   self.assertEqual(report.audit(r),1);self.assertEqual(json.loads((r/'result.json').read_text())['status'],'failed')
if __name__=='__main__':unittest.main()
