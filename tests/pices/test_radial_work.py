"""Check nodal radial powers and the shell work of the GP4 phase loads."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


LIB = Path(__file__).resolve().parents[2] / "lib"

FIXTURE = r"""
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "drive_solvers.h"
#include "pices_gp4.h"

enum { CAPS=2, NZ=3, NEL=3*NZ, NNO=8*NEL, DEPTHS=NZ+2, FIELDS=2+PHASE_TRANSITIONS };
static struct Eba_power_snapshot eba_power_cache;
static int shapes[CAPS+1][NEL+1], rotations[CAPS+1][NEL+1];
static double loads[LEGACY_PHASE_TRANSITIONS][NEL+1][24];

/* Supply assembled vectors independently of the nodal phase fields. */
const double *w70_force(struct All_variables *E, int e, int k)
{
    assert(pices_gp4_active(E) && e>=1 && e<=NEL);
    assert(k>=0 && k<LEGACY_PHASE_TRANSITIONS);
    return loads[k][e];
}

/* Geometry varies between cells, but each column shares its basis rotation. */
void get_global_shape_fn(struct All_variables *E, int e, struct Shape_function *N,
                         struct Shape_function_dx *Nx, struct Shape_function_dA *omega,
                         int p, int v, double rtf[4][9], int lev, int m)
{
    assert(p==0 && v==1 && lev==E->mesh.levmax);
    shapes[m][e]++;
    for(int i=1; i<=8; i++) omega->vpt[i] = (13*m+7*e+i)/79.0;
}

void construct_c3x3matrix_el(struct All_variables *E, int e, struct CC *cc,
                             struct CCX *ccx, int lev, int m, int p)
{
    rotations[m][e]++;
    for(int a=1; a<=8; a++)
        for(int i=1; i<=8; i++) {
            double t = (m+e+a-i)/27.0;
            cc->vpt[BVINDEX(3,1,a,i)] = sin(t)*cos(t);
            cc->vpt[BVINDEX(3,2,a,i)] = sin(t)*sin(t);
            cc->vpt[BVINDEX(3,3,a,i)] = cos(t);
        }
}

/* Scalar reference from cedc30a, with independent shell indexing. */
static void scalar_work(struct All_variables *E, double **force, double scale, double *out)
{
    struct Shape_function N;
    struct Shape_function_dx Nx;
    struct Shape_function_dA omega;
    double rtf[4][9];
    for(int m=1; m<=E->sphere.caps_per_proc; m++)
        for(int e=1; e<=NEL; e++) {
            get_global_shape_fn(E,e,&N,&Nx,&omega,0,1,rtf,E->mesh.levmax,m);
            if((e-1)%NZ==0)
                construct_c3x3matrix_el(E,e,&E->element_Cc,&E->element_Ccx,E->mesh.levmax,m,0);
            double integral = 0.0;
            for(int i=1; i<=8; i++) {
                double f = 0.0, ur = 0.0;
                for(int a=1; a<=8; a++) {
                    int node = E->ien[m][e].node[a];
                    double weight = E->N.vpt[GNVINDEX(a,i)];
                    f += weight * force[m][node];
                    for(int d=1; d<=3; d++) {
                        int eq = E->id[m][node].doff[d];
                        ur += weight * E->element_Cc.vpt[BVINDEX(3,d,a,i)] * E->U[m][eq];
                    }
                }
                integral += scale*f*ur*omega.vpt[i]*g_point[i].weight[2];
            }
            out[DEPTHS-1-E->lmesh.ezs-(e-1)%NZ] += integral;
        }
}
"""

DRIVER = r"""
int main(int argc, char **argv)
{
    static struct All_variables state;
    struct All_variables *E = &state;
    struct IEN ien[CAPS+1][NEL+1];
    struct ID id[CAPS+1][NNO+1];
    double u[CAPS+1][3*NNO], data[FIELDS][CAPS+1][NNO+1];
    double *caps[FIELDS][CAPS+1], **force[FIELDS];
    double actual[EBA_POWER_COUNT*DEPTHS]={0}, expected[EBA_POWER_COUNT*DEPTHS]={0};
    const int terms[] = {EBA_WTHERMAL,EBA_WCHEMICAL,EBA_W410,EBA_W520,EBA_W660,EBA_WpPv};
    const double scale = 0.037;
    const int gp4 = !strcmp(argv[2],"gp4");
    E->pices.enabled = strcmp(argv[2],"pg")!=0;
    E->pices.eba = strcmp(argv[2],"ba")!=0;
    E->control.eba_formulation = strcmp(argv[2],"no_eba")!=0;
    assert(!!pices_gp4_active(E)==gp4);
    E->control.pPv_enabled = strcmp(argv[1],"no_ppv")!=0;
    E->mesh.nsd=3; E->mesh.levmax=2; E->sphere.caps_per_proc=gp4 ? 1 : CAPS;
    E->lmesh.nel=NEL; E->lmesh.elz=NZ; E->lmesh.ezs=1; E->lmesh.nno=NNO;
    eba_power_cache.depth_count=DEPTHS;
    eba_power_cache.shell_integrals=actual;
    for(int i=1; i<=8; i++)
        for(int a=1; a<=8; a++) E->N.vpt[GNVINDEX(a,i)] = (1+(i+3*a)%8)/36.0;
    for(int m=1; m<=CAPS; m++) {
        E->ien[m]=ien[m]; E->id[m]=id[m]; E->U[m]=u[m];
        for(int n=1; n<=NNO; n++) {
            ien[m][1+(n-1)/8].node[1+(n-1)%8]=n;
            for(int d=1; d<=3; d++) {
                int eq = id[m][n].doff[d] = 3*n-d;
                u[m][eq] = cos(0.17*eq + m);
            }
        }
    }
    for(int k=0; k<FIELDS; k++) {
        int zero = (k>=2 && !strcmp(argv[1],"zero_phases")) ||
                   (terms[k]==EBA_W520 && !strcmp(argv[1],"no_520")) ||
                   (terms[k]==EBA_WpPv && !E->control.pPv_enabled);
        if(k>=2) E->control.phase[k-2].Ra = zero ? 0.0 : 1.0;
        force[k]=caps[k];
        for(int m=1; m<=CAPS; m++) {
            caps[k][m]=data[k][m];
            for(int n=1; n<=NNO; n++)
                data[k][m][n] = zero ? 0.0 : sin((k+1)*0.13*n-m)*(k+1);
        }
        if(gp4 && k>=2 && terms[k]!=EBA_WpPv) {
            for(int e=1; e<=NEL; e++) {
                double work=0.0;
                for(int q=0; q<24; q++) {
                    double f = zero ? 0.0 : sin((k+1)*0.27*e+q);
                    loads[k-2][e][q]=f;
                    /* The test numbers nodes consecutively and reverses each
                     * node's three equation indices. */
                    work+=f*u[1][24*(e-1)+3*(q/3)+2-q%3];
                }
                expected[terms[k]*DEPTHS+DEPTHS-1-E->lmesh.ezs-(e-1)%NZ]+=scale*work;
            }
        } else {
            scalar_work(E,force[k],scale,expected+terms[k]*DEPTHS);
        }
    }
    if(gp4) {
        force[2]=caps[FIELDS-1]; /* pPv remains nodal. */
        for(int k=3; k<FIELDS; k++) force[k]=NULL;
    }
    memset(shapes,0,sizeof shapes);
    memset(rotations,0,sizeof rotations);
    memset(&E->element_Cc,0,sizeof E->element_Cc);
    eba_radial_work(E,force,scale);
    for(int m=1; m<=E->sphere.caps_per_proc; m++)
        for(int e=1; e<=NEL; e++) {
            assert(shapes[m][e]==1);
            assert(rotations[m][e]==((e-1)%NZ==0));
        }
    for(int j=0; j<EBA_POWER_COUNT*DEPTHS; j++)
        if(!isfinite(actual[j]) || memcmp(actual+j,expected+j,sizeof(double))) {
            fprintf(stderr,"term %d depth %d got %a expected %a\n",
                    j/DEPTHS,j%DEPTHS,actual[j],expected[j]);
            return 1;
        }
    return 0;
}
"""


class RadialWork(unittest.TestCase):
    def test_single_pass_matches_scalar_work(self):
        solver = (LIB / "Drive_solvers.c").read_text()
        start = solver.index("static void eba_shell_add(")
        end = solver.index("static void eba_full_viscous_action(", start)
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "radial.c"
            binary = Path(tmp) / "radial"
            source.write_text(FIXTURE + solver[start:end] + DRIVER)
            subprocess.run([os.environ.get("MPICC", "mpicc"), "-std=gnu99", "-O2",
                            "-I", str(LIB), str(source), "-lm", "-o", str(binary)], check=True)
            for path in ("pg", "ba", "no_eba", "gp4"):
                for case in ("all", "no_ppv", "no_520", "zero_phases"):
                    with self.subTest(path=path, case=case):
                        subprocess.run([binary, case, path], check=True, cwd=tmp)


if __name__ == "__main__":
    unittest.main()
