/* Standalone W85 reservoir test with a synthetic Q1 column and two heat substeps. */
#include <math.h>
#include <float.h>
#include <string.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "pices.h"
#ifndef RES_MPI
/* Single-process fixture needs headers, with no network or launcher. */
#define MPI_Bcast(a,b,c,d,e) ((void)0)
#define MPI_Allreduce(a,b,n,d,op,c) memcpy((b),(a),(n)*sizeof(double))
#define MPI_Reduce(a,b,n,d,op,id,c) memcpy((b),(a),(n)*sizeof(double))
#define MPI_Abort(a,b) abort()
#endif
const char *pices_diagnostic_names[PD_NVALUES]={
 "dt_nd","time_nd","energy_before_nd","energy_after_nd","remap_nd",
 "capacity_rebase_nd","heat_storage_nd","boundary_reaction_nd",
 "ta_storage_nd","reconciliation_nd","closure_residual_nd","heat_residual_nd",
 "particle_count_global","particle_Tmin_K","particle_Tmax_K","particle_Tmean_count_K",
 "grid_Tmin_K","grid_Tmax_K","energy_scale_J","source_scale_W_m3","internal_input_nd","adiabatic_sink_nd",
 "viscous_input_nd","phase_sink_nd","viscous_raw_nd"};
static struct Pices_diagnostics diagnostics;
void pices_fail(struct All_variables *E,const char *message)
{ fprintf(stderr,"%s\n",message);MPI_Abort(E->parallel.world,1); }
static int fixed(struct All_variables *E,int n){ return 0; }
static void get_global_shape_fn(struct All_variables *E,int e,
    struct Shape_function *GN,struct Shape_function_dx *dx,struct Shape_function_dA *omega,
    int a,int b,double rtf[4][9],int lev,int c)
{ for(int g=1;g<=8;g++)omega->vpt[g]=.125; }
#include "w85_reservoir.h"
static struct All_variables variables;
int main(int argc,char **argv)
{
    struct All_variables *E=&variables;
    int nr=1;
#ifdef RES_MPI
    MPI_Init(&argc,&argv);
    E->parallel.world=MPI_COMM_WORLD;
    MPI_Comm_rank(E->parallel.world,&E->parallel.me);
    MPI_Comm_size(E->parallel.world,&nr);
#endif
    struct IEN ien[7];
    double levels[8]={0,2891,2200,1500,660,410,200,0};
    double z[29],x[29],y[29],rho[8],cp[8],tref[8],c24[7],*comp[24]={0};
    double gp_k[56],emass[56],q[7*PD_NQ]={0},rhs[29]={0};
    double T[29],remap[29],projected[29],after[29],h1[29],h2[29],alpha[29];
    float v[29];
    E->lmesh.noz=7;E->lmesh.nel=6;E->lmesh.nno=28;
    E->sphere.ro=1;E->sphere.ri=1-2891./6371;
    E->data.radius_km=6371;E->data.kappa0=1e-6;E->data.rho0=4000;
    E->data.Cp0=1280;E->data.Ttop=300;E->data.k0=5.12;
    E->data.ref_temperature=3400;E->data.scalet=6371e3*6371e3/1e-6/(365.25*86400*1.e6);
    E->pices.eba=1;E->fp=stdout;
    E->ien[1]=ien;E->sx[1][3]=z;E->x[1][1]=x;E->x[1][2]=y;E->x[1][3]=z;
    E->sphere.cap[1].V[3]=v;
    E->refstate.rho=rho;E->refstate.heat_capacity=cp;E->refstate.Tref=tref;
    E->pices.gp_k=gp_k;E->pices.emass=emass;
    E->composition.on=1;E->composition.ncomp=24;E->composition.comp_el[1]=comp;
    comp[23]=c24;
    E->trace.ntracers[1]=28;E->trace.basicq[1][2]=z;
    diagnostics.q=q;
    for(int i=1;i<=7;i++) {
        rho[i]=cp[i]=1;tref[i]=.45;
        for(int a=0;a<4;a++) {
            int n=a*7+i;
            x[n]=(a==1 || a==2);y[n]=a>=2;z[n]=1-levels[i]/6371.;
            v[n]=2*x[n]-1;
            T[n]=.5+.01*v[n];remap[n]=T[n]+.05;projected[n]=remap[n]+.01;
            after[n]=projected[n]+v[n]*.02;alpha[n]=.15;
            h1[n]=after[n]+.05;h2[n]=h1[n]+.05;
            if(i<=6) {ien[i].node[1+a]=n;ien[i].node[5+a]=n+1;}
        }
    }
    for(int e=1;e<=6;e++) {
        c24[e]=.25;
        q[e*PD_NQ+PD_INTERNAL]=.1;
        q[e*PD_NQ+PD_ADI]=.045;
        q[e*PD_NQ+PD_VISC]=.05;
        q[e*PD_NQ+PD_PHASE]=.005;
        q[e*PD_NQ+PD_RAW]=.075;
        for(int a=1;a<=8;a++){gp_k[8*e+a-1]=1;emass[8*e+a-1]=.125;}
    }
    for(int g=1;g<=8;g++)for(int a=1;a<=8;a++)E->N.vpt[GNVINDEX(a,g)]=.125;
    for(int step=1;step<=10;step++) {
        E->monitor.solution_cycles=step;
        w85_res_begin(E,T);
        w85_res_before(E,T);
        w85_res_remap(E,remap);
        w85_res_ta(E,remap,projected,after,1,alpha);
        w85_res_heat(E,after,h1,rhs,.0001);
        w85_res_heat(E,h1,h2,rhs,.0001);
        double values[PD_NVALUES]={0};
        values[PD_DT]=.0002;values[PD_BEFORE]=3*nr;values[PD_REMAP]=.30*nr;
        values[PD_RECON]=.06*nr;values[PD_HEAT]=.6*nr;values[PD_AFTER]=3.96*nr;
        values[PD_QINTERNAL]=.6*nr;values[PD_QADI]=.27*nr;values[PD_QVISC]=.30*nr;
        values[PD_QPHASE]=.03*nr;values[PD_QRAW]=.45*nr;
        values[PD_ENERGY_SCALE]=E->data.rho0*6371e3*6371e3*6371e3*E->data.Cp0*E->data.ref_temperature;
        w85_res_finish(E,h2,values);
        if(!E->parallel.me) {
            values[PD_TIME]=values[PD_DT]*step;values[PD_PARTICLES]=28*nr;
            values[PD_TPMIN]=values[PD_GRIDMIN]=2442;
            values[PD_TPMAX]=values[PD_GRIDMAX]=2646;
            values[PD_TPMEAN]=2544;
            printf("PICES_DIAGNOSTICS step=%d stage=accepted_step scope=global",step);
            for(int i=0;i<PD_NVALUES;i++)
                printf(" %s=%.17g",pices_diagnostic_names[i],values[i]);
            printf("\n");
        }
    }
#ifdef RES_MPI
    MPI_Finalize();
#endif
    return 0;
}
