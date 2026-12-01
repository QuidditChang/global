"""Fail-closed replay checks and layered thermal plots (Python 3.8+)."""
import json,math,re,sys
from pathlib import Path

def read(path):
    out={k:[] for k in ['PICES_DIAGNOSTICS','THERMAL_AUDIT_STAGE','THERMAL_AUDIT_SOURCE','THERMAL_AUDIT_FLUX','THERMAL_AUDIT_INTERFACE']}
    for line in path.read_text().splitlines():
        tag=line.split(' ',1)[0]
        if tag in out:
            d=dict(re.findall(r'(\w+)=([^\s]+)',line))
            for k,v in list(d.items()):
                try:d[k]=float(v)
                except ValueError:pass
            out[tag].append(d)
    return out

def audit(root):
    plan=json.loads((root/'plan.json').read_text());start=plan['restart_step']
    c=read(root/'control/DATA/0/global.log');d=read(root/'diagnostic/DATA/0/global.log')
    ctrl={int(v['step']):v for v in c['PICES_DIAGNOSTICS'] if v['step']>start}
    diag={int(v['step']):v for v in d['PICES_DIAGNOSTICS'] if v['step']>start}
    errors=[];worst=0
    if {int(v['id']) for v in d['THERMAL_AUDIT_INTERFACE']}!={0,1}:errors.append('Missing native interface definitions')
    for tag,records in d.items():
        for record in records:
            if any(not math.isfinite(v) for v in record.values() if isinstance(v,float)):errors.append('Nonfinite diagnostic '+tag)
    if sorted(ctrl)!=list(range(start+1,start+6)):errors.append('Control did not complete exactly five thermal steps')
    if sorted(diag)!=list(range(start+1,start+plan['diagnostic_steps']+1)):errors.append('Diagnostic step sequence incomplete')
    for step,v in ctrl.items():
        if step not in diag:continue
        for k,x in v.items():
            if not isinstance(x,float) or not k.endswith('_nd'):continue
            y=diag[step][k];tol=1e-12+1e-10*max(abs(x),abs(y));err=abs(x-y)/tol
            worst=max(worst,err)
            if not math.isfinite(err) or err>1:errors.append('Diagnostic changes replay: step %d %s'%(step,k))
    stages={};sources={};flux={}
    for v in d['THERMAL_AUDIT_STAGE']:stages.setdefault(int(v['step']),{})[v['stage']]=v
    for v in d['THERMAL_AUDIT_SOURCE']:sources.setdefault(int(v['step']),{})[int(v['band'])]=v
    for v in d['THERMAL_AUDIT_FLUX']:flux.setdefault(int(v['step']),{})[int(v['interface'])]=v
    for step,v in diag.items():
        st=stages.get(step,{})
        for name in ['before_transport','after_remap','after_preheat_ta','accepted']:
            if name not in st:errors.append('Missing stage %d %s'%(step,name))
        for name,key in [('before_transport','energy_before_nd'),('accepted','energy_after_nd')]:
            if name in st:
                total=sum(st[name]['energy%d_nd'%b] for b in range(3))
                if abs(total-v[key])>1e-10*max(1,abs(v[key])):errors.append('Layer/global storage mismatch')
        if len(sources.get(step,{}))!=3 or len(flux.get(step,{}))!=2:errors.append('Missing source/flux records')
        else:
            for f in flux[step].values():
                if not all(math.isfinite(v) for v in f.values() if isinstance(v,float)) or f['area_nd']<=0:errors.append('Invalid interface flux')
            for k,key in [('internal_nd','internal_input_nd'),('viscous_nd','viscous_input_nd'),('adiabatic_sink_nd','adiabatic_sink_nd'),('phase_sink_nd','phase_sink_nd'),('ta_nd','ta_storage_nd')]:
                total=sum(sources[step][b][k] for b in range(3))
                if abs(total-v[key])>1e-10*max(1,abs(v[key])):errors.append('Layer/global source mismatch '+k)
        if abs(v['closure_residual_nd'])>1e-10:errors.append('Per-step global closure failed')
    result=dict(status='passed' if not errors else 'failed',errors=errors[:40],control_comparison_max_tolerance_ratio=worst,
                tolerance='absolute 1e-12 + relative 1e-10 for paired global diagnostic values',
                interfaces=d['THERMAL_AUDIT_INTERFACE'],completed_steps=len(diag),
                interpretation='Face fluxes are independent GLL radial estimates; mismatch with remap is NOT automatically numerical heating.')
    (root/'result.json').write_text(json.dumps(result,indent=2))
    if errors:return 1
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ss=sorted(diag);energy=lambda s,tag:np.array([stages[s][tag]['energy%d_nd'%b] for b in range(3)])
    sec=6371000**2/1e-6;x=np.array(ss)-start
    pscale=np.array([diag[s]['energy_scale_J']/sec/1e12 for s in ss]);dt=np.array([diag[s]['dt_nd'] for s in ss])
    delta={tag:np.array([energy(s,end)-energy(s,begin) for s in ss])*pscale[:,None]/dt[:,None] for tag,begin,end in [('remap','before_transport','after_remap'),('TA','after_remap','after_preheat_ta'),('heat_and_capacity','after_preheat_ta','accepted')]}
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    for b,label in enumerate(['0–upper interface','Between interfaces','Deep mantle']):
        axes[0,0].plot(x,delta['remap'][:,b],label=label)
        axes[0,1].plot(x,delta['heat_and_capacity'][:,b],label=label)
    for j in range(2):
        ax=axes[1,j]
        for key,label in [('advective_T_nd','Advective sensible T'),('conductive_deeper_nd','Conductive: deeper side'),('conductive_shallower_nd','Conductive: shallower side')]:ax.plot(x,[flux[s][j][key]*pscale[i] for i,s in enumerate(ss)],label=label)
        ax.set_title('Native interface %d: upward flux estimates'%j)
    axes[0,0].set_title('Frozen-capacity remap storage rate');axes[0,1].set_title('Heat stage + capacity update storage rate')
    for ax in axes.flat:ax.set_xlabel('Steps since restart');ax.set_ylabel('TW');ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.tight_layout();fig.savefig(root/'thermal_diagnostic.png',dpi=160);fig.savefig(root/'thermal_diagnostic.pdf')
    (root/'parsed_diagnostics.json').write_text(json.dumps(d))
    print(json.dumps(result,indent=2));return 0
if __name__=='__main__':sys.exit(audit(Path(sys.argv[1])))
