#!/usr/bin/env python3
"""Single-element W85 checks, with identity collectives and a two-layer surface mean.
Does not run the solver. Execute with python3 -B tools/w85/phase_check.py.
"""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile
from phase_columns import records, compare
from numpy.testing import assert_allclose

lib=Path(__file__).resolve().parents[2]/'lib'


def function(text, signature):
    start=text.index(signature)
    i=text.index('{',start)+1
    n=1
    while n:
        n += (text[i]=='{')-(text[i]=='}')
        i+=1
    return text[start:i]


common=r"""
#include "element_definitions.h"
#include "global_defs.h"
#include "phase_change.h"
#include <assert.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <float.h>
#include <math.h>
#define MPI_Allreduce(a,b,n,d,op,c) memcpy((b),(a),(n)*sizeof(*(a)))
#define MPI_Reduce(a,b,n,d,op,id,c) memcpy((b),(a),(n)*sizeof(double))
#define MPI_Bcast(a,b,c,d,e) ((void)0)
#define MPI_Abort(a,b) abort()
static struct All_variables state;

void get_global_shape_fn(struct All_variables *E,int e,struct Shape_function *GN,
        struct Shape_function_dx *dx,struct Shape_function_dA *dv,int p,int s,
        double rtf[][9],int l,int cap) {
    memset(dx,0,sizeof(*dx));
    for(int g=1;g<=8;g++) {
        double z=g_point[g].x[2];
        rtf[1][g]=1.; rtf[3][g]=1./(.75+.002*z); dv->vpt[g]=.004/8.;
        for(int a=1;a<=8;a++) {
            double sign=a<=4?-1.:1.;
            E->N.vpt[GNVINDEX(a,g)]=(1.+sign*z)/8.;
            dx->vpt[GNVXINDEX(2,a,g)]=sign/(4.*.004);
        }
    }
}
void remove_horiz_ave2(struct All_variables *E,double **v) {
    for (int k=1;k<=2;k++) {
        double sum=0;
        for(int n=k;n<=8;n+=2) sum+=v[1][n];
        for(int n=k;n<=8;n+=2) v[1][n]-=sum/4;
    }
}
#include "w85_phase.h"
"""
fixture=r"""
int main(void) {
    struct All_variables *E=&state;
    struct IEN ien[2];
    double xyz[4][9]={{0}},constant[]={0,1.,1.},ref[]={0,.5,.5},temp[9]={0};
    float velocity[9]={0},phase[4][9]={{0}};
    E->sphere.ro=1.; E->mesh.nsd=3; E->sphere.caps_per_proc=1;
    E->mesh.noz=2; E->lmesh.nzs=1; E->parallel.nprocz=1; E->fp=stdout;
    E->lmesh.nel=1; E->lmesh.elz=1; E->lmesh.noz=2; E->lmesh.nno=8;
    E->control.surface_temp=.125; E->pices.eba=E->pices.enabled=1;
    E->refstate.rho=E->refstate.gravity=E->refstate.heat_capacity=constant;
    E->refstate.Tref=ref;E->data.radius_km=6371;E->data.ref_temperature=3400;
    E->T[1]=temp;E->sphere.cap[1].V[3]=velocity;E->ien[1]=ien;
    for(int d=1;d<=3;d++) E->sx[1][d]=xyz[d];
    for(int a=1;a<=8;a++) {
        int n=1+offset[a].vector[0]+2*offset[a].vector[1]+4*offset[a].vector[2];
        ien[1].node[a]=n;velocity[n]=.01;
        xyz[3][n]=a<=4?.748:.752; temp[n]=.5;
    }
    E->control.pPv_enabled=1;E->control.pPv_k_ratio=1;
    for (int j=0;j<4;j++) {
        struct Phase_transition *p=&E->control.phase[j];
        p->depth=.25; p->transT=.5; p->inv_width=250;
        p->clapeyron=.25; p->entropy_jump=-.02;p->Ra=100;
        E->phase_B[j][1]=phase[j];
    }
    E->monitor.solution_cycles=9;
    assert(!w85_phase_due(E));
    E->monitor.solution_cycles=10;
    assert(w85_phase_due(E));
#ifdef W85_PHASE_HEAT_HOOKS
    double ledger[7]={0},cap[16]={0},g[9]={0},ds=.001;
    E->pices.gp_capacity=cap;
    for (int n=1;n<=8;n++) g[n]=temp[n]+.001;
    for (int q=1;q<=8;q++) {
        double sech=1/cosh(.5*g_point[q].x[2]);
        double common=3*.625*E->control.phase[0].entropy_jump*.5*250*sech*sech;
        cap[7+q]=1-common*.25;
        ledger[0]+=.004/8*cap[7+q]*(g[1]-temp[1]);
        ledger[4]+=.004/8*common*velocity[1]*ds;
    }
    w85_phase_begin(E);
    w85_phase_accept(E,temp,g,ds);
    w85_phase_finish(E,ledger);
#else
    double tmp[9]={0},*b[NCS]={NULL,tmp};
    for(int n=1;n<=8;n++) {
        temp[n]+=.004*(n/2-1);
        tmp[n]=1.5*temp[n];
    }
    w85_buoy_begin(E,b);
    for(int j=0;j<4;j++) for(int n=1;n<=8;n++) {
        phase[j][n]=phase_change_fraction_at_temperature(E,j,1,n,temp[n]);
        if(j==3) tmp[n]-=E->control.phase[j].Ra*(double)phase[j][n];
        else tmp[n]-=E->control.phase[j].Ra*(phase[j][n]-phase_change_reference_fraction(E,j,1,n));
    }
    remove_horiz_ave2(E,b);
    w85_buoy_end(E,b);
#endif
    return 0;
}
"""


def radial_mpi(fns):
    """Two synthetic radial partitions share one node. Verify real MPI collection."""
    source='\n'.join(line for line in common.splitlines() if not line.startswith('#define MPI_'))
    test=fixture.replace('    E->lmesh.nel=1;', '''    MPI_Init(NULL,NULL);
    E->parallel.world=MPI_COMM_WORLD;
    MPI_Comm_rank(MPI_COMM_WORLD,&E->parallel.me);
    E->mesh.noz=3; E->lmesh.nzs=1+E->parallel.me; E->parallel.nprocz=2;
    E->lmesh.nel=1;''').replace('xyz[3][n]=a<=4?.748:.752;',
        'xyz[3][n]=(a<=4?.748:.752)+.004*E->parallel.me;').replace(
        '    return 0;', '    MPI_Finalize(); return 0;')
    with tempfile.TemporaryDirectory() as tmp:
        f=Path(tmp)/'two.c'
        f.write_text(source+'\n'+fns+test)
        exe=f.with_suffix('')
        subprocess.run([os.environ.get('MPICC','mpicc'),'-std=gnu99','-O1','-I',str(lib),
                        str(f),'-o',str(exe),'-lm'],check=True)
        log=f.with_suffix('.log')
        text=subprocess.check_output([os.environ.get('MPIEXEC','mpirun'),'-np','2',str(exe)],
                text=True,env={**os.environ,'PICES_W85_PHASE_INTERVAL':'10'})
        log.write_text(text)
        rows=list(records(log))
        assert rows
        for _,_,_,a in rows:
            assert_allclose(a[:,0],[.244,.248,.252])
        print('PASS W85 two-rank radial stack',len(rows),'columns at 3 radial points')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mpi',action='store_true',help='add a two-rank MPI column assembly check')
    args=parser.parse_args()
    src=(lib/'Phase_change.c').read_text()
    fns='\n'.join(function(src,name+'(') for name in [
        'int phase_change_count','double phase_change_entropy','int phase_change_thermal_active',
        'void phase_change_state','float phase_change_reference_fraction',
        'float phase_change_fraction_at_temperature','double phase_change_density_fraction'])
    with tempfile.TemporaryDirectory() as tmp:
        output=''
        for kind in ('heat','buoy'):
            f=Path(tmp)/'test.c'
            f.write_text(('#define W85_PHASE_HEAT_HOOKS\n' if kind=='heat' else '')+common+fns+fixture)
            exe=f.with_suffix('')
            subprocess.run([os.environ.get('MPICC','mpicc'),'-std=gnu99','-O1','-I',str(lib),str(f),'-o',str(exe),'-lm'],check=True)
            output+=subprocess.check_output([str(exe)],text=True,env={**os.environ,'PICES_W85_PHASE_INTERVAL':'10'})
        path=Path(tmp)/'global.log'
        path.write_text(output)
        rows=[r for b in records(path) for r in compare(*b)]
        assert {r['term'] for r in rows}=={'pressure','capacity_storage','force'}
        for r in rows:
            if r['stage']=='buoy':
                assert r['node_X_max_error']<1e-7 and r['node_force_max_error_nd']<2e-5
            if r['term']=='pressure' and r['phase']==3:
                assert r['native_nd']==0 and r['reference_nd']==0
        for line in output.splitlines():
            a=dict(x.split('=',1) for x in line.split()[1:])
            if line.startswith('W85_PHASE_CHECK '):
                assert float(a['overlap410_520'])==1.
                assert float(a['max_capacity_mismatch_nd'])<1e-12
                assert abs(float(a['storage_residual_nd']))<1e-17
                assert abs(float(a['pressure_residual_nd']))<1e-17
            if line.startswith('W85_PHASE_BUOY '):
                assert float(a['max_closure_nd'])<1e-10
            if line.startswith('W85_PHASE_HEAT '):
                phase=int(a['phase'])
                for k,v in [('pressure','pressure_input_nd'),('capacity_storage','capacity_storage_nd')]:
                    x=next(r for r in rows if r['phase']==phase and r['term']==k)
                    assert_allclose(x['native_nd'],float(a[v]),rtol=1e-12,atol=1e-17)
    print('PASS W85 phase hooks and offline column checks (synthetic geometry, identity collectives)')
    if args.mpi:
        radial_mpi(fns)


if __name__=='__main__':
    main()
