/* Four-point radial phase loads. Include in Pan_problem_misc_functions.c only.
 * E->buoyancy and W85_PHASE_BUOY retain the old nodal comparator for geoid
 * and legacy diagnostics. The Stokes RHS and the mechanical split instead
 * share the element loads below. Rebuild on EVERY get_buoyancy invocation.
 * One 3-D cap per rank. The PICES mesh is fixed during a run. */
void get_global_shape_fn(struct All_variables *,int,struct Shape_function *,
                         struct Shape_function_dx *,struct Shape_function_dA *,
                         int,int,double [4][9],int,int);
void construct_c3x3matrix_el(struct All_variables *,int,struct CC *,struct CCX *,int,int,int);
void get_global_1d_shape_fn(struct All_variables *,int,struct Shape_function1 *,
                            struct Shape_function1_dA *,int,int);
void remove_horiz_ave2(struct All_variables *,double **);

#define W70_ASSERT(ok) do { if(!(ok)){ \
    fprintf(stderr,"W70_MOMENTUM failure rank=%d line=%d %s\n",E->parallel.me,__LINE__,#ok); \
    MPI_Abort(E->parallel.world,74); }}while(0)

struct W70_load { double f[3][24]; };
static struct W70_load *w70_load;
static double *w70_base[NCS];
static int w70_ready;

const double *w70_force(struct All_variables *E,int e,int phase)
{
    W70_ASSERT(w70_ready && e>=1 && e<=E->lmesh.nel && phase>=0 && phase<3);
    return w70_load[e].f[phase];
}

const double *w70_background(struct All_variables *E,int m)
{
    W70_ASSERT(w70_ready && m==1);
    return w70_base[m];
}

static void w70_begin(struct All_variables *E,double **buoy)
{
    W70_ASSERT(E->sphere.caps_per_proc==1 && E->mesh.nsd==3 &&
               E->lmesh.noz==E->lmesh.elz+1 && LEGACY_PHASE_TRANSITIONS==3);
    w70_ready=0;
    if(!w70_load) {
        w70_load=calloc(E->lmesh.nel+1,sizeof(*w70_load));
        w70_base[1]=calloc(E->lmesh.nno+1,sizeof(double));
        W70_ASSERT(w70_load && w70_base[1]);
    }
    memcpy(w70_base[1]+1,buoy[1]+1,E->lmesh.nno*sizeof(double));
}

static double w70_X(const struct Phase_transition *p,double z,double t,double rg)
{
    double q,x,dT,dr;
    phase_change_state(p,z,t,1.,rg,0.,&q,&x,&dT,&dr);
    return x;
}

static void w70_assemble(struct All_variables *E)
{
    /* x in [0,1]. Weights for [-1,1] because dOmega already includes dr/2. */
    static const double x[4]={0.06943184420297371,0.33000947820757187,
                              0.66999052179242813,0.93056815579702629};
    static const double w[4]={0.34785484513745386,0.65214515486254614,
                              0.65214515486254614,0.34785484513745386};
    static int first=1;
    const int lev=E->mesh.levmax, ez=E->lmesh.elz, bins=4*ez;
    double *m=calloc(7*bins,sizeof(double)), *res;
    double local[3]={0},world[3];
    int i,e,j,h,k,p,d;
    W70_ASSERT(m);
    res=m+4*bins;
    /* Keep the original pPv density term on the nodal path. */
    for(i=1;i<=E->lmesh.nno;i++) {
        j=(i-1)%E->lmesh.noz+1;
        if(E->control.pPv_enabled && E->control.phase[pPv_PHASE_INDEX].Ra!=0.)
            w70_base[1][i]-=E->control.phase[pPv_PHASE_INDEX].Ra*
                phase_change_density_fraction(E,pPv_PHASE_INDEX,1,i,
                    E->phase_B[pPv_PHASE_INDEX][1][i]);
        w70_base[1][i]*=E->refstate.gravity[j];
    }
    remove_horiz_ave2(E,w70_base);

    /* Store the 16 raw samples in the first 16 entries of each force.
     * All horizontal ranks reduce the same radial slot and phase. */
    for(e=1;e<=E->lmesh.nel;e++) {
        struct Shape_function1 M;
        struct Shape_function1_dA da;
        double a=E->sx[1][3][E->ien[1][e].node[1]];
        double b=E->sx[1][3][E->ien[1][e].node[5]];
        W70_ASSERT(b>a && a>0.);
        j=(e-1)%ez+1;
        get_global_1d_shape_fn(E,e,&M,&da,0,1);
        for(h=1;h<=4;h++) {
            double t0=0.,t1=0.,xyz[3]={0},chord,area=da.vpt[GMVGAMMA(0,h)];
            for(i=1;i<=4;i++) {
                double H=E->M.vpt[GMVINDEX(i,h)];
                int node=E->ien[1][e].node[i];
                t0+=H*E->T[1][node];
                t1+=H*E->T[1][E->ien[1][e].node[i+4]];
                for(d=0;d<3;d++)xyz[d]+=H*E->X[lev][1][d+1][node];
            }
            chord=sqrt(xyz[0]*xyz[0]+xyz[1]*xyz[1]+xyz[2]*xyz[2])/a;
            for(k=0;k<4;k++) {
                int bin=(j-1)*4+k;
                double l=1.-x[k],u=x[k],g0=E->refstate.gravity[j],g1=E->refstate.gravity[j+1];
                double rg=l*g0*E->refstate.rho[j]+u*g1*E->refstate.rho[j+1];
                double z=E->sphere.ro-(l*a+u*b)*chord;
                double t=l*t0+u*t1, tr=l*E->refstate.Tref[j]+u*E->refstate.Tref[j+1];
                m[3*bins+bin]+=area;
                for(p=0;p<3;p++) {
                    const struct Phase_transition *q=&E->control.phase[p];
                    double F=-(double)q->Ra*(l*g0+u*g1)*(w70_X(q,z,t,rg)-w70_X(q,z,tr,rg));
                    w70_load[e].f[p][4*(h-1)+k]=F;
                    m[p*bins+bin]+=area*F;
                }
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,m,4*bins,MPI_DOUBLE,MPI_SUM,E->parallel.horizontal_comm);
    for(i=0;i<bins;i++) {
        W70_ASSERT(m[3*bins+i]>0.);
        for(p=0;p<3;p++)m[p*bins+i]/=m[3*bins+i];
    }
    /* Spherical extrusion gives a radial-invariant basis and detJ/r^2.
     * Match the independently validated frozen.c integration and full
     * native boundary lifting. Cache the unmasked, per-element vectors. */
    for(e=1;e<=E->lmesh.nel;e++) {
        struct Shape_function N;
        struct Shape_function_dx dx;
        struct Shape_function_dA dv;
        struct Shape_function1 M;
        struct Shape_function1_dA da;
        double rtf[4][9],f[3][24]={{0}};
        double a=E->sx[1][3][E->ien[1][e].node[1]];
        double b=E->sx[1][3][E->ien[1][e].node[5]];
        j=(e-1)%ez+1;
        get_global_1d_shape_fn(E,e,&M,&da,0,1);
        get_global_shape_fn(E,e,&N,&dx,&dv,0,1,rtf,lev,1);
        if(j==1)construct_c3x3matrix_el(E,e,&E->element_Cc,&E->element_Ccx,lev,1,0);
        for(h=1;h<=4;h++) {
            double D[3][2]={{0}},area=da.vpt[GMVGAMMA(0,h)];
            double r0=a+.5*(1.+g_point[h].x[2])*(b-a);
            if(first) {
                double rt=a+.5*(1.+g_point[h+4].x[2])*(b-a);
                W70_ASSERT(fabs((dv.vpt[h+4]/dv.vpt[h])*(r0/rt)*(r0/rt)-1.)<1.e-5);
            }
            for(k=0;k<4;k++) {
                int bin=(j-1)*4+k;
                double l=1.-x[k],u=x[k],s=(l*a+u*b)/r0;
                double wt=w[k]*dv.vpt[h]*s*s;
                for(p=0;p<3;p++) {
                    double F=w70_load[e].f[p][4*(h-1)+k]-m[p*bins+bin];
                    res[p*bins+bin]+=area*F;
                    D[p][0]+=l*wt*F;
                    D[p][1]+=u*wt*F;
                }
            }
            for(i=1;i<=8;i++)for(d=1;d<=3;d++) {
                double coeff=E->M.vpt[GMVINDEX((i-1)%4+1,h)]*
                    E->element_Cc.vpt[BVINDEX(3,d,i,h)];
                for(p=0;p<3;p++)f[p][(i-1)*3+d-1]+=D[p][(i-1)/4]*coeff;
            }
        }
        memcpy(w70_load[e].f,f,sizeof(f));
    }
    MPI_Allreduce(MPI_IN_PLACE,res,3*bins,MPI_DOUBLE,MPI_SUM,E->parallel.horizontal_comm);
    for(i=0;i<bins;i++)for(p=0;p<3;p++) {
        double err=fabs(res[p*bins+i]/m[3*bins+i])/fmax(1.,fabs(E->control.phase[p].Ra));
        W70_ASSERT(isfinite(err) && err<1.e-11);
        local[p]=fmax(err,local[p]);
    }
    free(m);
    if(first || w85_phase_due(E)) {
        MPI_Allreduce(local,world,3,MPI_DOUBLE,MPI_MAX,E->parallel.world);
        if(!E->parallel.me) {
            if(first) {
                const char *label="W70_MOMENTUM phases=410,520,660 horizontal=2x2 radial=4 direct=1 pPv=nodal W85_PHASE_BUOY=nodal_comparator\n";
                fputs(label,E->fp);
                fputs(label,stderr);
            }
            fprintf(E->fp,"W70_GP_MEAN step=%d err_over_Ra_410=%.12g err_over_Ra_520=%.12g err_over_Ra_660=%.12g\n",
                    E->monitor.solution_cycles,world[0],world[1],world[2]);
            fflush(E->fp);
        }
    }
    first=0;
    w70_ready=1;
}
#undef W70_ASSERT
