#!/usr/bin/env python3
"""Aggregate rank-local timings, verify complete sampling and paired state equality."""
import argparse,collections,csv,hashlib,json,math,re,statistics
from pathlib import Path

def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
def stats(values):
 v=sorted(values);return dict(mean=statistics.mean(v),p50=statistics.median(v),p95=v[min(len(v)-1,math.ceil(.95*len(v))-1)],maximum=max(v))
def load_records(folder,stem,ranks,steps):
 result={}
 for rank in range(ranks):
  path=folder/('%s_rank_%04d.jsonl'%(stem,rank));by_step={}
  for line in path.open():
   d=json.loads(line)
   if d['step'] in steps:
    if d['rank']!=rank or d['step'] in by_step:raise ValueError('Duplicate/misidentified timing: '+str(path))
    by_step[d['step']]=d
  if set(by_step)!=steps:raise ValueError('Missing sampled steps: '+str(path))
  result[rank]=by_step
 return result

def main():
 p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args();root=a.root;meta=json.loads((root/'experiment.json').read_text());ranks=meta['ranks'];steps=set(range(meta['step']+meta['warmup']+1,meta['stop_step']+1))
 for case in ['control','diagnostic']:
  if (root/case/'exit_code.txt').read_text().strip()!='0':raise ValueError('Solver failed: '+case)
 py=load_records(root/'diagnostic/timing','python',ranks,steps);c=load_records(root/'diagnostic/timing','c',ranks,steps)
 labels=sorted(set(k for rs in py.values() for d in rs.values() for k in d['stages']));rows=[]
 critical={s:max(range(ranks),key=lambda r:py[r][s]['total']) for s in steps}
 for label in labels:
  # Same-rank critical-path accounting is additive; independent phase maxima are not.
  values=[py[critical[s]][s]['stages'].get(label,0) for s in sorted(steps)]
  maxima=[max(py[r][s]['stages'].get(label,0) for r in range(ranks)) for s in sorted(steps)]
  rows.append(dict(stage=label,**stats(values),independent_rank_max_mean=statistics.mean(maxima)))
 totals=[py[critical[s]][s]['total'] for s in sorted(steps)]
 unaccounted=[py[critical[s]][s]['total']-sum(py[critical[s]][s]['stages'].values()) for s in sorted(steps)]
 rows.append(dict(stage='driver_other',**stats(unaccounted),independent_rank_max_mean=''))
 with (root/'python_stage_times.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 # C exclusive times can be summed within a rank; inclusive values overlap.
 labels=sorted(set(k for rs in c.values() for d in rs.values() for k in d['timers']));cr=[]
 for label in labels:
  ex=[c[critical[s]][s]['timers'].get(label,{}).get('exclusive',0) for s in sorted(steps)]
  inc=[c[critical[s]][s]['timers'].get(label,{}).get('inclusive',0) for s in sorted(steps)]
  calls=[c[critical[s]][s]['timers'].get(label,{}).get('calls',0) for s in sorted(steps)]
  cr.append(dict(stage=label,exclusive_mean=statistics.mean(ex),inclusive_mean=statistics.mean(inc),calls_mean=statistics.mean(calls)))
 for s in steps:
  for r in range(ranks):
   d=c[r][s]['timers'];total=d['pices_advance']['inclusive'];accounted=sum(x['exclusive'] for x in d.values())
   if abs(total-accounted)>max(1e-6,total*1e-6):raise ValueError('C timer nesting/accounting mismatch')
 with (root/'c_stage_times.csv').open('w') as f:
  w=csv.DictWriter(f,fieldnames=cr[0]);w.writeheader();w.writerows(cr)
 # Aggregate restriction diagnostics without altering the solver's collective sequence.
 events={};heat_rank_counts=[]
 for r in range(ranks):
  count=0
  for line in (root/'diagnostic/timing'/('heat_rank_%04d.jsonl'%r)).open():
   d=json.loads(line)
   if d['step'] not in steps:continue
   count+=1;key=(d['step'],d['remaining'],d['attempt'])
   if key not in events:events[key]=dict(d,seen=0,cap_rank=r,k_rank=r,phase_rank=r)
   e=events[key];e['seen']+=1
   if e['ds']!=d['ds'] or e['accepted']!=d['accepted']:raise ValueError('Heat trials differ between ranks')
   for field,rankfield in [('capacity_ratio_local','cap_rank'),('k_ratio_local','k_rank'),('phase_ratio_local','phase_rank')]:
    if d[field]>e[field]:e[field]=d[field];e[rankfield]=r
   e['invalid_local']=max(e['invalid_local'],d['invalid_local'])
  heat_rank_counts.append(count)
 if len(set(heat_rank_counts))!=1 or any(e['seen']!=ranks for e in events.values()):raise ValueError('Incomplete heat trial diagnostics')
 limits=collections.Counter();rejects=collections.Counter();accepted=0
 for e in events.values():
  if e['attempt']==0:
   choices={'remaining':e['remaining'],'diffusion':e['dt_heat'],'temperature_rate':.01/e['maxrate_global'] if e['maxrate_global']>0 else float('inf')}
   limits[min(choices,key=choices.get)]+=1
  if e['accepted']:accepted+=1
  else:
   for field,name in [('capacity_ratio_local','capacity'),('k_ratio_local','conductivity'),('phase_ratio_local','phase')]:
    if e[field]>1:rejects[name]+=1
   if e['invalid_local']:rejects['invalid_temperature']+=1
 (root/'heat_trials_global.json').write_text(json.dumps(list(events.values()),indent=2)+'\n')
 # Same starting checkpoint + same numerical trajectory. Compare serialized accepted state bytes.
 checked=0;mismatches=[]
 for f in (root/'control/DATA').glob('*/*chkpt*'):
  if f.name.endswith(('.json','.manifest')):continue
  m=re.search(r'\.chkpt\.\d+\.(\d+)(?:\.pices\.state)?$',f.name)
  if not m or int(m[1])<=meta['step']:continue
  other=root/'diagnostic/DATA'/f.relative_to(root/'control/DATA')
  checked+=1
  if not other.exists() or digest(f)!=digest(other):mismatches.append(str(f.relative_to(root)))
 if checked==0:raise ValueError('No output checkpoints available for numerical equivalence check')
 def time_rows(case):
  rows={}
  for line in (root/case/'DATA/0/global.time').open():
   v=line.split()
   if len(v)==5 and int(v[0]) in steps:rows[int(v[0])]=list(map(float,v[1:]))
  if set(rows)!=steps:raise ValueError('Incomplete global.time '+case)
  return rows
 off,on=time_rows('control'),time_rows('diagnostic')
 clock_equal=all(off[s][:2]==on[s][:2] for s in steps)
 result=dict(sample_steps=len(steps),warmup=meta['warmup'],total_critical_rank=stats(totals),python_stages=rows,
             c_stages=cr,heat_initial_limits=dict(limits),heat_rejection_reasons=dict(rejects),accepted_heat_substeps=accepted,
             checkpoint_files_compared=checked,checkpoint_mismatches=mismatches,clock_and_dt_equal=clock_equal,
             control_global_time_mean=statistics.mean(off[s][3] for s in steps),timed_global_time_mean=statistics.mean(on[s][3] for s in steps),
             notes=['Critical-rank Python stages are additive; independent phase maxima are not.',
                    'C inclusive times overlap; use exclusive times for cost allocation.',
                    'Control/timed share the diagnostic binary; PICES_TIMING is the only profiling switch.',
                    'global.time is written before some outputs; full-step Python timing includes all scheduled outputs.',
                    'No online postprocessing in either replay. Different job placement and file cache can affect comparison with production.'])
 result['python_stages']=rows
 result['status']='PASS' if not mismatches and clock_equal else 'NUMERICAL_MISMATCH'
 (root/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
 text=['M1 short replay: '+result['status'],'Sample: %d steps after %d warmup steps'%(len(steps),meta['warmup']),
       'Mean full-step wall time (slowest rank): %.3f s'%statistics.mean(totals),'Python stages on that same rank:']
 text+=['  %-28s %9.3f s'%(r['stage'],r['mean']) for r in sorted(rows,key=lambda r:r['mean'],reverse=True)]
 text+=['C exclusive breakdown:']+['  %-28s %9.3f s'%(r['stage'],r['exclusive_mean']) for r in sorted(cr,key=lambda r:r['exclusive_mean'],reverse=True)]
 text+=['Initial heat limits: '+str(dict(limits)),'Rejected trials: '+str(dict(rejects)),'Checkpoint byte comparison: %d files, %d mismatches'%(checked,len(mismatches)),
        'Control/timed mean global.time: %.3f / %.3f s'%(result['control_global_time_mean'],result['timed_global_time_mean'])]
 (root/'summary.txt').write_text('\n'.join(text)+'\n');print('\n'.join(text))
 if result['status']!='PASS':raise SystemExit(2)
if __name__=='__main__':main()
