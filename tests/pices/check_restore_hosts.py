"""Check same-partition restoration of a particle on a shared face.

Compile the solver's locator, particle validation and composition count
checks on a pair of adjacent affine squares with a one-rank MPI stub.
"""
import os
from pathlib import Path
import subprocess
import tempfile

lib = Path(__file__).resolve().parents[2] / "lib"
s = (lib / "Full_tracer_advection.c").read_text()
p = (lib / "Pices.c").read_text()
restore = p[p.index("void pices_restore("):]
assert restore.index("pices_restore_particles(E);") < restore.index("composition_check(E);")
assert "E->trace.ielement" not in restore[:restore.index("composition_check(E);")]

def part(src, start, end, pos=0):
    i=src.index(start,pos)
    return src[i:src.index(end,i)]
def fn(src,start, pos=0):
    i=src.index(start,pos)
    return src[i:src.index('\n}',i)+2]+'\n'
pre=r'''
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>
struct All_variables {
 FILE *fp;
 struct {int enabled,volume_mode,slot;} pices;
 struct {int me,world,nprocz;} parallel;
 struct {int elx,ely,elz,nel,noz;} lmesh;
 struct {int levmax;} mesh;
 struct {int solution_cycles;double elapsed_time;} monitor;
 struct {double timestep;} advection;
 struct {int capid[2]; double ro;} sphere;
 struct {double radius_km,Ttop,ref_temperature;} data;
 struct {int node[9];} ien[2][3];
 struct {double area;} eco[2][3];
 double sx[2][4][17],x[2][4][17];
 struct {
  FILE *fpt;
  int istat_elements_checked,istat1,regtoel[2][3][2];
  int ntracers[2],ielement[2][4],nflavors,ntracer_flavor[2][2][3];
  double *basicq[2][12],extraq[2][2][4],shape_coefs[2][3][10][3];
  double xcap[1][5],ycap[1][5],zcap[1][5],theta_cap[1][5],phi_cap[1][5];
  double cos_theta[1][5],sin_theta[1][5],cos_phi[1][5],sin_phi[1][5];
  int (*iget_element)(struct All_variables*,int,int,int,double,double,double,double,double,double);
 } trace;
};
#define MPI_LONG_LONG_INT 1
#define MPI_SUM 2
#define MPI_MAX 3
#define iget_regel(...) 1
#define icheck_column_neighbors(...) -1
#define icheck_all_columns(...) -1
#define full_icheck_cap(...) 1
#define pices_motion_enabled(...) 0
#define coverage_statistics(...) ((void)0)
#define empty_audit(...) ((void)0)
#define pt_on() 1
int icheck_processor_shell(struct All_variables *E,int j,double rad){return 1;}
void pices_coverage_probe(struct All_variables *e,int *c,int m,int empty){}
static void pices_fail(struct All_variables *e,const char *why){fprintf(stderr,"%s\n",why);exit(72);}
static void spherical_to_uv(struct All_variables *e,int c,double t,double p,double *u,double *v){*u=t;*v=p;}
static void MPI_Allreduce(long long *a,long long *b,int n,int t,int op,int world){
 assert(n==5 || n==6);
 memcpy(b,a,n*sizeof(long long));
}
static double reduce(struct All_variables *e,double v,int op){return v;}
'''
code=pre+fn(s,'static void get_2dshape(',s.index('void full_get_velocity('))
code+=part(s,'static int pices_simplex(','/* Observational context')
code+=part(s,'static int icheck_element_column(','    /* surface coords of element nodes */',s.index('void full_get_velocity('))+'abort();}\n'
code+=fn(s,'static int iget_radial_element(',s.index('int full_iget_element('))
code+=fn(s,'static int pices_validated_host(')+fn(s,'int full_iget_element(').replace('    int icheck_processor_shell();', '')
code+=fn(s,'int pices_motion_host_valid(')
code+=part(p,'static int *coverage_before;','static void capture_particle_coverage')
code+=fn(p,'static void report_empty_elements(')
code+=fn(p,'int pices_temperature_valid(')+fn(p,'static void pices_restore_particles(')
code+=r'''
int main(int argc,char **argv){
 struct All_variables store={0},*E=&store;
 double q[12][4]={{0}};
 for(int k=0;k<12;k++)E->trace.basicq[1][k]=q[k];
 E->data.Ttop=300.;E->data.ref_temperature=3400.;E->pices.slot=1;
 E->lmesh.noz=5;
 E->pices.enabled=1;E->lmesh.elx=2;E->lmesh.ely=E->lmesh.elz=1;E->lmesh.nel=2;
 E->trace.iget_element=full_iget_element;E->trace.nflavors=1;E->trace.ntracers[1]=3;
 E->trace.regtoel[1][0][1]=2;E->trace.regtoel[1][1][1]=1;E->trace.regtoel[1][2][1]=2;
 E->trace.fpt=stderr;E->fp=stdout;E->monitor.solution_cycles=50;
 for(int e=1;e<=2;e++){
    E->eco[1][e].area=1;
    for(int a=1;a<=8;a++){
      int n=8*(e-1)+a;E->ien[1][e].node[a]=n;
      E->sx[1][3][n]=a<=4?.75:1.;
    }
    double left=e-1;
    double c[2][9]={{1+left,-1,0,-left,1,-1,0,0,1},{1,0,-1,-left,1,0,left,-1,1}};
    for(int wedge=1;wedge<=2;wedge++)for(int i=1;i<=9;i++)
        E->trace.shape_coefs[1][wedge][i][e]=c[wedge-1][i-1];
 }
 for(int p=1;p<=3;p++) {
    E->trace.basicq[1][0][p]=p==1?.25:(p==2?1.+atof(argv[2]):1.75);
    E->trace.basicq[1][1][p]=.5;
    E->trace.basicq[1][2][p]=.875;
    int host=(p==1)?1:2;
    E->trace.ielement[1][p]=host;
    E->trace.ntracer_flavor[1][0][host]++;
 }
 if(!strcmp(argv[1],"bad_host"))E->trace.ielement[1][2]=-99;
 if(!strcmp(argv[1],"radial"))q[2][2]=.74;
 if(!strcmp(argv[1],"on_top"))q[2][2]=1.;
 if(!strcmp(argv[1],"bad_Tp"))E->trace.extraq[1][1][2]=NAN;
 if(!strcmp(argv[1],"bad_counts"))E->trace.ntracer_flavor[1][0][1]++;
 if(!strcmp(argv[1],"disabled"))E->trace.iget_element=NULL;
 E->trace.istat_elements_checked=41;E->trace.istat1=3;
 struct All_variables before=*E;
 double q0[12][4];memcpy(q0,q,sizeof(q));
 pices_restore_particles(E);
 assert(!memcmp(q0,q,sizeof(q)));
 assert(!memcmp(&before.trace,&E->trace,sizeof(E->trace)));
 report_empty_elements(E);
 return 0;
}
'''
# A blind search accepts host 1 on the common face; host 2 is equally valid.
tests = [
    ('face', 0, 0, 'blind_changed=1 blind_unresolved=0 blind_count_mismatch_elements=2'),
    ('near_face', 5e-11, 0, 'blind_changed=1 blind_unresolved=0 blind_count_mismatch_elements=2'),
    ('interior', 1e-6, 0, 'blind_changed=0 blind_unresolved=0 blind_count_mismatch_elements=0'),
    ('disabled', 0, 0, 'blind_probed=0'),
    ('on_top', 0, 0, 'blind_unresolved=1'),
    ('outside', -1e-5, 72, 'PICES_RESTART_INVALID rank=0 step=50 particle=2 saved=2'),
    ('bad_host', 0, 72, 'PICES_RESTART_INVALID rank=0 step=50 particle=2 saved=-99'),
    ('radial', 0, 72, 'invalid_saved=1'),
    ('bad_Tp', 0, 72, 'invalid restored Tp'),
    ('bad_counts', 0, 72, 'PICES_BALANCE_FAILURE rank=0 step=50 before=3 after=3 invalid_hosts=0 count_mismatch_elements=1')
]
with tempfile.TemporaryDirectory() as tmp:
    c=Path(tmp)/'restart.c'
    c.write_text(code)
    exe=c.with_suffix('')
    subprocess.run(['cc','-std=gnu11','-O2',str(c),'-o',str(exe),'-lm'],check=True)
    for mode,offset,rc,message in tests:
        env=dict(os.environ, PICES_W85_PHASE_INTERVAL='10')
        if mode=='disabled':
            del env['PICES_W85_PHASE_INTERVAL']
        trial=subprocess.run([str(exe),mode,str(offset)],env=env,text=True,capture_output=True)
        result=trial.stdout+trial.stderr
        assert trial.returncode==rc and message in result,(mode,trial.returncode,result)
        if rc==0:
            assert 'delta=0 invalid_hosts=0 count_mismatch_elements=0' in result
print('PASS: stored hosts retained on shared faces, blind audit isolated, invalid inputs rejected')
