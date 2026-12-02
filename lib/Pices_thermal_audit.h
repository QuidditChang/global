#ifndef PICES_THERMAL_AUDIT_H
#define PICES_THERMAL_AUDIT_H
/* Read-only, opt-in diagnostics. Element partitions conserve the sum of the
 * frozen-capacity storage. Face fluxes are independent radial estimates, not
 * the discrete PIC transport operator and not an asserted closure residual. */
#include "CBF_face_geometry.h"
static int pta_on(void) {
 const char *s=getenv("PICES_THERMAL_AUDIT");return s && !strcmp(s,"1");
}
static double pta_r[2];
static int pta_ready;
static void pta_init(struct All_variables *E) {
 int j,n;double target,local,global,r,chosen;
 if(pta_ready)return;
 for(j=0;j<2;j++) {
  target=1.0-(j?2200.0:660.0)/E->data.radius_km;local=DBL_MAX;
  for(n=1;n<=E->lmesh.nno;n++)local=fmin(local,fabs(E->sx[1][3][n]-target));
  MPI_Allreduce(&local,&global,1,MPI_DOUBLE,MPI_MIN,E->parallel.world);
  chosen=0;
  for(n=1;n<=E->lmesh.nno;n++) {r=E->sx[1][3][n];if(fabs(fabs(r-target)-global)<1e-12)chosen=fmax(chosen,r);}
  MPI_Allreduce(&chosen,&pta_r[j],1,MPI_DOUBLE,MPI_MAX,E->parallel.world);
  if(E->parallel.me==0)fprintf(E->fp,"THERMAL_AUDIT_INTERFACE id=%d requested_km=%.0f actual_km=%.17g radius_nd=%.17g\n",j,j?2200.:660.,(1-pta_r[j])*E->data.radius_km,pta_r[j]);
 }
 pta_ready=1;
}
static int pta_band(struct All_variables *E,int e) {
 int a;double r=0;for(a=1;a<=8;a++)r+=E->sx[1][3][E->ien[1][e].node[a]]/8;
 return r>=pta_r[0]?0:(r>=pta_r[1]?1:2);
}
static void pta_stage(struct All_variables *E,const double *T,const char *stage,int substep) {
 int e,a,b;double v[3]={0,0,0},all[3];
 if(!pta_on() || !E->pices.emass)return;
 pta_init(E);
 for(e=1;e<=E->lmesh.nel;e++) {b=pta_band(E,e);for(a=1;a<=8;a++)v[b]+=E->pices.emass[e*8+a-1]*T[E->ien[1][e].node[a]];}
 MPI_Allreduce(v,all,3,MPI_DOUBLE,MPI_SUM,E->parallel.world);
 if(E->parallel.me==0)fprintf(E->fp,"THERMAL_AUDIT_STAGE step=%d substep=%d stage=%s energy0_nd=%.17g energy1_nd=%.17g energy2_nd=%.17g\n",E->monitor.solution_cycles,substep,stage,all[0],all[1],all[2]);
}
static void pta_faces(struct All_variables *E,const double *T,const char *stage) {
 /* Each side contributes its own estimate. No angular remeshing. The upper
  * face of the deeper cell uniquely supplies area, volume and advective flux.
  * rho*Cp is the reference sensible capacity (latent heat excluded). */
 int j,e,a,n,iz,side,d;double local[12]={0},all[12];
 if(!pta_on())return;pta_init(E);
 for(e=1;e<=E->lmesh.nel;e++) {
  double lower=0,upper=0,tl=0,tu=0,k=0;
  for(a=1;a<=4;a++){n=E->ien[1][e].node[a];lower+=E->sx[1][3][n]/4;tl+=T[n]/4;n=E->ien[1][e].node[a+4];upper+=E->sx[1][3][n]/4;tu+=T[n]/4;}
  for(a=0;a<8;a++)k+=E->pices.gp_k[e*8+a]/8;
  for(j=0;j<2;j++)for(side=0;side<2;side++)if(fabs((side?upper:lower)-pta_r[j])<1e-10) {
   double x[4][3],area[4],sum=0;
   for(a=0;a<4;a++){n=E->ien[1][e].node[a+1+4*side];for(d=0;d<3;d++)x[a][d]=E->x[1][d+1][n];}
   CBF_face_gll_mass(x,area);
   for(a=0;a<4;a++)sum+=area[a];
   local[j*6+(side?4:5)]+=-k*(tu-tl)/(upper-lower)*sum;
   if(side)for(a=0;a<4;a++) {
    double cap,vr;n=E->ien[1][e].node[a+5];iz=(n-1)%E->lmesh.noz+1;
    cap=E->refstate.rho[iz]*E->refstate.heat_capacity[iz];vr=E->sphere.cap[1].V[3][n];
    local[j*6]+=area[a];local[j*6+1]+=vr*area[a];
    local[j*6+2]+=cap*T[n]*vr*area[a];
    local[j*6+3]+=cap*(T[n]+E->data.Ttop/E->data.ref_temperature)*vr*area[a];
   }
  }
 }
 MPI_Allreduce(local,all,12,MPI_DOUBLE,MPI_SUM,E->parallel.world);
 if(E->parallel.me==0)for(j=0;j<2;j++)fprintf(E->fp,"THERMAL_AUDIT_FLUX step=%d stage=%s interface=%d area_nd=%.17g volume_out_nd=%.17g advective_T_nd=%.17g advective_absoluteT_nd=%.17g conductive_deeper_nd=%.17g conductive_shallower_nd=%.17g method=native_Q1_GLL_radial_estimate\n",E->monitor.solution_cycles,stage,j,all[j*6],all[j*6+1],all[j*6+2],all[j*6+3],all[j*6+4],all[j*6+5]);
}
static void pta_sources(struct All_variables *E,double dt) {
 int e,j,b;double v[3*PD_NQ],all[3*PD_NQ];
 if(!pta_on())return;memset(v,0,sizeof(v));
 for(e=1;e<=E->lmesh.nel;e++){b=pta_band(E,e);for(j=0;j<PD_NQ;j++)v[b*PD_NQ+j]+=diagnostics.q[e*PD_NQ+j]*diagnostics.volume[e]*dt;}
 MPI_Allreduce(v,all,3*PD_NQ,MPI_DOUBLE,MPI_SUM,E->parallel.world);
 if(E->parallel.me==0)for(b=0;b<3;b++)fprintf(E->fp,"THERMAL_AUDIT_SOURCE step=%d band=%d internal_nd=%.17g viscous_nd=%.17g adiabatic_sink_nd=%.17g phase_sink_nd=%.17g ta_nd=%.17g\n",E->monitor.solution_cycles,b,all[b*PD_NQ+PD_INTERNAL],all[b*PD_NQ+PD_VISC],all[b*PD_NQ+PD_ADI],all[b*PD_NQ+PD_PHASE],all[b*PD_NQ+PD_TA]);
}
#endif
