/* Included by Pices.c for EBA phase quadrature. The mesh is a Q1
 * extrusion of each spherical face. At fixed horizontal GP the Cartesian
 * position scales with shell radius, the volume Jacobian with its square.
 * The same geometry is used by momentum.h. */
#ifndef W70_HEAT_GP4_H
#define W70_HEAT_GP4_H
enum { W70_NQ=16 };
struct W70HeatPoint {
    double N[9],rho,cp,vol,temperature,capacity,pressure;
    double X[PHASE_TRANSITIONS],C[PHASE_TRANSITIONS],P[PHASE_TRANSITIONS];
};
static inline void w70_eval_heat(struct All_variables *E,int e,int q,
    const struct Shape_function_dA *omega,double rtf[4][9],const double *field,
    struct W70HeatPoint *p,int with_pressure)
{
    /* Abscissae on [0,1], weights on [-1,1] as omega includes dr/2. */
    static const double x[4]={0.06943184420297371,0.33000947820757187,
                               0.66999052179242813,0.93056815579702629};
    static const double weight[4]={0.34785484513745386,0.65214515486254614,
                                    0.65214515486254614,0.34785484513745386};
    const int h=(q-1)%4+1,k=(q-1)/4;
    const int lo=E->ien[1][e].node[1],hi=E->ien[1][e].node[5];
    const int z=(lo-1)%E->lmesh.noz+1;
    const double a=E->sx[1][3][lo],b=E->sx[1][3][hi],u=x[k],l=1.-u;
    const double base=a+.5*(1.+g_point[h].x[2])*(b-a);
    const double ratio=(l*a+u*b)/base,chord_inv=rtf[3][h]*base;
    const double depth=E->sphere.ro-ratio/rtf[3][h];
    const double rg0=E->refstate.rho[z]*E->refstate.gravity[z];
    const double rg1=E->refstate.rho[z+1]*E->refstate.gravity[z+1];
    const double rg=l*rg0+u*rg1,drg=(rg1-rg0)*chord_inv/(b-a);
    double ur=0.,t=0.;
    int i,j;
    p->vol=weight[k]*omega->vpt[h]*ratio*ratio;
    if(!(p->vol>0.) || !(b>a) || !isfinite(p->vol) || !isfinite(depth))
        pices_fail(E,"W70 invalid radial geometry");
    for(i=1;i<=4;i++) {
        const double H=E->M.vpt[GMVINDEX(i,h)];
        const int bot=E->ien[1][e].node[i],top=E->ien[1][e].node[i+4];
        p->N[i]=l*H;p->N[i+4]=u*H;
        t+=p->N[i]*field[bot]+p->N[i+4]*field[top];
        if(with_pressure)
            ur+=p->N[i]*E->sphere.cap[1].V[3][bot]+p->N[i+4]*E->sphere.cap[1].V[3][top];
    }
    p->temperature=t;
    p->rho=l*E->refstate.rho[z]+u*E->refstate.rho[z+1];
    p->cp=l*E->refstate.heat_capacity[z]+u*E->refstate.heat_capacity[z+1];
    p->capacity=p->rho*p->cp;
    p->pressure=0.;
    for(j=0;j<PHASE_TRANSITIONS;j++) {
        double arg,dT,dr,coeff;
        p->X[j]=p->C[j]=p->P[j]=0.;
        if(j>=phase_change_count(E))continue;
        phase_change_state(&E->control.phase[j],depth,t,1.,rg,drg,&arg,&p->X[j],&dT,&dr);
        coeff=p->rho*(t+E->control.surface_temp)*phase_change_entropy(E,j);
        p->C[j]=coeff*dT;
        p->P[j]=-coeff*dr*ur;
        p->capacity+=p->C[j];
        p->pressure+=p->P[j];
    }
    if(!isfinite(p->capacity) || !(p->capacity>0.) || !isfinite(p->pressure))
        pices_fail(E,"W70 nonpositive effective capacity or nonfinite phase term");
}
static inline void w70_heat_point(struct All_variables *E,int e,int q,
    const struct Shape_function_dA *omega,double rtf[4][9],const double *field,
    struct W70HeatPoint *p)
{
    w70_eval_heat(E,e,q,omega,rtf,field,p,1);
}
#endif
