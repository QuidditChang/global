/* EBA heat operator included by Pices.c. The current Gauss-point
 * conductivity must be evaluated on each frozen temperature field. */
struct direct_load {
    double *rhs, *totals, *adi, *visc, *raw;
#ifdef DIRECT_AUDIT
    double max_scaled, max_abs, conservation, dissipation;
#endif
};

static void direct_gradient(const double grad[9][3], const double temperature[9],
                            double wk, double diffusion[9], double upper[9])
{
    double dT[3]={0}, l1[3]={0};
    int a,d;
    for(a=1;a<=8;a++) for(d=0;d<3;d++) {
        dT[d]+=grad[a][d]*temperature[a];
        l1[d]+=fabs(grad[a][d]);
    }
    /* D = K T. Triangle inequality gives sum_b |K_ab| <= upper[a].
     * Do not drop fixed columns: their values drive the interior. */
    for(a=1;a<=8;a++) for(d=0;d<3;d++) {
        double t=wk*grad[a][d];
        diffusion[a]+=t*dT[d];
        upper[a]+=fabs(t)*l1[d];
    }
}

static void direct_source(struct All_variables *E, struct direct_load *s,
                          int e, int g, double w, double internal)
{
    int a;
    double *q=diagnostics.trial+e*PD_NQ;
    double adi=s->adi[e],visc=s->visc[e],raw=s->raw[e];
    diagnostics.volume[e]+=w;
    q[PD_INTERNAL]+=w*internal;
    q[PD_ADI]+=w*adi;
    q[PD_VISC]+=w*visc;
    q[PD_RAW]+=w*raw;
    s->totals[0]+=w*internal;
    s->totals[1]-=w*adi;
    s->totals[2]+=w*visc;
    s->totals[4]+=w*raw;
    for(a=1;a<=8;a++) {
        double qnode=w*E->N.vpt[GNVINDEX(a,g)]*(internal-adi+visc);
        s->rhs[E->ien[1][e].node[a]]+=qnode;
        if(E->pices.p4) E->pices.element_source[e*8+a-1]+=qnode;
    }
}

/* Only when the cheap bound could restrict this substep. Use the original
 * summation order, frozen k and exchanged capacity. A single scratch K_e
 * suffices. All ranks take the same path because the bound is global. */
static void direct_exact_limit(struct All_variables *E)
{
    struct PICES_STATE *p=&E->pices;
    struct Shape_function GN;
    struct Shape_function_dx dx;
    struct Shape_function_dA omega;
    int e,g,a,b,d,n;
    double rtf[4][9],grad[9][3],bound=0;
    memset(p->rate,0,(E->lmesh.nno+1)*sizeof(double));
    for(e=1;e<=E->lmesh.nel;e++) {
        double ke[64]={0};
        get_global_shape_fn(E,e,&GN,&dx,&omega,0,1,rtf,E->mesh.levmax,1);
        for(g=1;g<=8;g++) {
            double wk=omega.vpt[g]*g_point[g].weight[2]*p->gp_k[e*8+g-1];
            for(a=1;a<=8;a++) {
                grad[a][0]=dx.vpt[GNVXINDEX(0,a,g)]*rtf[3][g];
                grad[a][1]=dx.vpt[GNVXINDEX(1,a,g)]*rtf[3][g]/sin(rtf[1][g]);
                grad[a][2]=dx.vpt[GNVXINDEX(2,a,g)];
            }
            for(a=1;a<=8;a++) for(b=1;b<=8;b++) for(d=0;d<3;d++)
                ke[(a-1)*8+b-1]+=wk*grad[a][d]*grad[b][d];
        }
        for(a=1;a<=8;a++) for(b=1;b<=8;b++)
            p->rate[E->ien[1][e].node[a]]+=fabs(ke[(a-1)*8+b-1]);
    }
    exchange(E,p->rate);
    for(n=1;n<=E->lmesh.nno;n++) if(!fixed(E,n)) {
        double rate=p->rate[n]/p->mass[n];
        if(!isfinite(rate)) pices_fail(E,"invalid exact heat limit");
        bound=fmax(bound,rate);
    }
    bound=reduce(E,bound,MPI_MAX);
    p->dt_heat=bound>0 ? .8/bound : DBL_MAX;
}

#ifdef DIRECT_AUDIT
/* The audit variant alone materializes the reference matrix on this field.
 * Compare with an absolute product scale, including near-isothermal cells. */
static void direct_check_element(struct All_variables *E, struct direct_load *s, int e,
                                 const double t[9], const double diffusion[9],
                                 const double upper[9])
{
    int a,b;
    double sum=0,norm=0,work=0,work_scale=0;
    for(a=1;a<=8;a++) {
        double z=0,abs_sum=0,row=0;
        for(b=1;b<=8;b++) {
            double k=E->pices.K[e*64+(a-1)*8+b-1];
            z+=k*t[b];
            abs_sum+=fabs(k*t[b]);
            row+=fabs(k);
        }
        double err=fabs(diffusion[a]-z),scale=fmax(abs_sum,DBL_MIN);
        if(!isfinite(err) || !isfinite(upper[a]) || row>upper[a]*(1+1e-12)
           || err>1e-11*scale) pices_fail(E,"direct diffusion or row bound mismatch");
        s->max_abs=fmax(s->max_abs,err);
        s->max_scaled=fmax(s->max_scaled,err/scale);
        sum+=diffusion[a]; norm+=abs_sum;
        work+=t[a]*diffusion[a]; work_scale+=fabs(t[a])*abs_sum;
    }
    s->conservation=fmax(s->conservation,fabs(sum)/fmax(norm,DBL_MIN));
    s->dissipation=fmax(s->dissipation,-work/fmax(work_scale,DBL_MIN));
    if(s->conservation>1e-11 || s->dissipation>1e-11)
        pices_fail(E,"direct diffusion violates conservation or dissipation");
}
#endif
