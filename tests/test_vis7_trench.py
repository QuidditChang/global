"""Check the Vis7 production plate-boundary dispatch and fixed XJ geometry."""
import os
from pathlib import Path
import subprocess
import tempfile


lib = Path(__file__).resolve().parents[1] / 'lib'
src = (lib / 'Viscosity_structures.c').read_text()
pb = src.index('void visc_from_PB(E,EEta,propogate)')
helpers = src[src.index('/* Fixed-geometry caps shared'):pb]
start = src.index('    case 7:', pb)
dispatch = src[start:src.index('    case 1:', start)]

prefix = r"""
#include <assert.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include "element_definitions.h"
#include "global_defs.h"
static struct All_variables state;
void myerror(struct All_variables *E, char *msg) { abort(); }
"""
wrapper = r"""
static void apply(struct All_variables *E, float **EEta) {
    switch (E->viscosity.RHEOL) {
"""
checks = r"""
    }
}

int main(void) {
    struct All_variables *E=&state;
    float values[65], *eta[2]={NULL,values};
    const float r=1.-100./6371.;
    /* Independent checks of both shoulders at half-width and the two
     * centers. The sloping shoulder here lies outside the vertical band. */
    assert(fabs(trench_viscosity_cap(r,0.f)-(100.-99.*cos(M_PI/4.)))<1.e-5);
    assert(fabs(trench_viscosity_cap(r,-.345565f)-(100.-99.*cos(M_PI/16.)))<.001);
    assert(trench_viscosity_cap(.97f,.095565f)==1.f);
    assert(trench_viscosity_cap(.969f,.095565f)==FLT_MAX);
    assert(trench_viscosity_cap(r,1.f)==FLT_MAX);
    assert(trench_viscosity_cap(1.f,-.05f)<1.1f);

    E->mesh.nsd=3; E->sphere.caps_per_proc=1;
    E->lmesh.elx=E->lmesh.ely=E->lmesh.elz=2;
    E->lmesh.nxs=3; E->lmesh.nys=5; E->mesh.nox=9;
    E->ien[1]=calloc(9,sizeof(*E->ien[1]));
    E->sx[1][3]=calloc(28,sizeof(*E->sx[1][3]));
    for(int y=1;y<=2;y++) for(int x=1;x<=2;x++) for(int z=1;z<=2;z++) {
        int e=(y-1)*4+(x-1)*2+z, n=y*9+x*3+z+1;
        E->ien[1][e].node[7]=n;
        E->sx[1][3][n]=(z==2?r:.95f);
    }
    for(int j=1;j<=64;j++) values[j]=j%8?150.f:.2f;
    E->viscosity.RHEOL=7;
    E->control.lith_age=1;
    apply(E,eta); /* static ages, no distance field */
    E->control.lith_age=0; E->control.lith_age_time=1;
    apply(E,eta);
    E->control.lith_age=1;
    E->flag_depth2=calloc(82,sizeof(float));
    for(int n=1;n<=81;n++) E->flag_depth2[n]=1.f;
    E->flag_depth2[4+5*9]=.095565f;
    E->flag_depth2[5+5*9]=-.25f;
    E->flag_depth2[4+6*9]=0.f;
    for(int mode=71;mode<=72;mode++) {
        E->viscosity.RHEOL=mode;
        apply(E,eta);
    }
    for(int j=1;j<=64;j++) assert(values[j]==(j%8?150.f:.2f));
    E->viscosity.RHEOL=7;
    apply(E,eta);
    for(int e=1;e<=8;e++) for(int g=1;g<=8;g++) {
        double expected=150.;
        if(e==2 || e==4) expected=1.;
        if(e==6) expected=100.-99.*cos(M_PI/4.);
        if(g==8) expected=.2;
        assert(fabs(values[(e-1)*8+g]-expected)<1.e-5);
    }
    return 0;
}
"""
with tempfile.TemporaryDirectory() as tmp:
    test = Path(tmp) / 'trench'
    test.with_suffix('.c').write_text(prefix + helpers + wrapper + dispatch + checks)
    subprocess.run([os.environ.get('MPICC', 'mpicc'), '-std=gnu99', '-I'+str(lib),
                    str(test.with_suffix('.c')), '-lm', '-o', str(test)], check=True)
    subprocess.run([str(test)], check=True)
print('PASS: Vis7 trench centers, shoulders, depth, MPI offsets, activation and upper bounds')
