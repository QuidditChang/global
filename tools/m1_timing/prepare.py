#!/usr/bin/env python3
"""Pin one complete M1 checkpoint; create two isolated, identical restarts."""
import argparse,hashlib,json,shutil
from pathlib import Path
import restart_support as support
BASE='59ba6085241cd28a8f5e8bb016474e7761b7a118'
M1='cmbhf_EBA_Q0_30_Vis7_scold1.0_LLSVPsV0.02_B24_0.4_PICES_1.0Ga_pPv'
def main():
 p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--step',type=int);p.add_argument('--steps',type=int,default=120);p.add_argument('--warmup',type=int,default=20);a=p.parse_args()
 source=a.source.resolve(strict=True);root=a.output.absolute()
 if source.name!=M1:raise ValueError('Expected the exact M1 source directory')
 if (source/'solver_commit.txt').read_text().strip()!=BASE:raise ValueError('M1 solver identity changed; audit before using this package')
 if a.steps<=a.warmup or a.warmup<0:raise ValueError('Need steps > warmup >= 0')
 if root.exists():raise ValueError('Refusing existing experiment directory: '+str(root))
 if source==root or source in root.parents:raise ValueError('Use a separate experiment root, outside M1')
 support.SOURCES={BASE}
 step,files,commit=support.select(source,384,a.step,expected_schema=5)
 text=(source/'input.cfg').read_text();cfg=support.config(source/'input.cfg')
 if cfg.get('CitcomS.solver.tsolver','pices_projection')!='lumped':raise ValueError('Only M1 lumped projection is audited')
 root.mkdir(parents=True)
 template=root/'restart_template.cfg'
 template.write_text(support.rewrite(text,{('CitcomS','steps'):step+a.steps,('CitcomS.job','walltime'):'4 *hour'}))
 # First prepare pins checkpoint in hard links; second reads exactly the same step.
 for name in ['control','diagnostic']:
  support.prepare(source,root/name,template,ranks=384,step=step,expected_schema=5)
  (root/name/'timing').mkdir();(root/name/'affinity').mkdir()
 # Record every input identity and the instrumentation, not merely a base commit.
 checks={str(f.relative_to(source)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files if f.name.endswith(('.json','.manifest'))}
 meta=json.loads((root/'control/Restart/0'/('global.chkpt.0.%d.pices.json'%step)).read_text())
 record=dict(source=str(source),step=step,stop_step=step+a.steps,warmup=a.warmup,ranks=384,base_commit=BASE,checkpoint_time=meta['time'],checkpoint_dt=meta['dt'],checkpoint_metadata_sha256=checks,output_policy='preserve source frequencies; no online postprocessor',profiling='rank-local, no added MPI barriers/collectives')
 (root/'experiment.json').write_text(json.dumps(record,indent=2)+'\n')
 print(json.dumps({k:v for k,v in record.items() if k!='checkpoint_metadata_sha256'},indent=2))
if __name__=='__main__':main()
