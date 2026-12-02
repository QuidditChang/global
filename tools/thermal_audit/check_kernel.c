#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "pices.h"
static struct Pices_diagnostics diagnostics;
#include "Pices_thermal_audit.h"
int main(int argc,char **argv) {
 struct All_variables *E=calloc(1,sizeof(*E));int rank,n,a,e,d,size;double T[17],saved[17];
 double radius[4]={.55,.65,.9,1},xy[4][2]={{0,0},{1,0},{1,1},{0,1}};
 MPI_Init(&argc,&argv);MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&size);
 E->parallel.world=MPI_COMM_WORLD;E->parallel.me=rank;E->lmesh.nno=16;E->lmesh.nel=3;E->lmesh.noz=4;
 E->data.radius_km=6371;E->data.Ttop=300;E->data.ref_temperature=3400;E->monitor.solution_cycles=1;E->fp=stdout;
 E->ien[1]=calloc(4,sizeof(*E->ien[1]));
 for(d=1;d<=3;d++){E->sx[1][d]=calloc(17,sizeof(double));E->x[1][d]=calloc(17,sizeof(double));E->sphere.cap[1].V[d]=calloc(17,sizeof(float));}
 /* Match production: legacy E->V is unallocated; velocity lives in sphere.cap. */
 E->refstate.rho=calloc(5,sizeof(double));E->refstate.heat_capacity=calloc(5,sizeof(double));
 for(n=1;n<=4;n++){E->refstate.rho[n]=3;E->refstate.heat_capacity[n]=2;}
 for(a=0;a<4;a++)for(e=0;e<4;e++){n=a*4+e+1;E->sx[1][3][n]=radius[e];E->x[1][1][n]=xy[a][0];E->x[1][2][n]=xy[a][1];E->x[1][3][n]=radius[e];E->sphere.cap[1].V[3][n]=2;T[n]=radius[e];}
 E->pices.emass=calloc(32,sizeof(double));E->pices.gp_k=calloc(32,sizeof(double));diagnostics.q=calloc(4*PD_NQ,sizeof(double));diagnostics.volume=calloc(4,sizeof(double));
 for(e=1;e<=3;e++){for(a=1;a<=4;a++){E->ien[1][e].node[a]=(a-1)*4+e;E->ien[1][e].node[a+4]=(a-1)*4+e+1;}
 for(a=0;a<8;a++){E->pices.emass[e*8+a]=.125;E->pices.gp_k[e*8+a]=4;}diagnostics.volume[e]=1;diagnostics.q[e*PD_NQ+PD_INTERNAL]=e;}
 memcpy(saved,T,sizeof(T));setenv("PICES_THERMAL_AUDIT","1",1);
 pta_stage(E,T,"test",0);pta_faces(E,T,"test");pta_sources(E,.1);
 if(memcmp(saved,T,sizeof(T)))MPI_Abort(MPI_COMM_WORLD,1);
 if(rank==0)printf("TEST_UNCHANGED ranks=%d\n",size);
 MPI_Finalize();return 0;
}
