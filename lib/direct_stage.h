/* Include after the matrix reference and before the accepted EBA step. */
#ifdef DIRECT_AUDIT
static void frozen_digest(struct All_variables *E,const double *totals,char out[65])
{
    struct PICES_STATE *p=&E->pices;
    size_t ne=E->lmesh.nel,nn=E->lmesh.nno;
    PicesSHA sha;
    pices_sha_init(&sha);
    pices_sha_add(&sha,p->mass+1,nn*sizeof(double));
    pices_sha_add(&sha,p->emass+8,ne*8*sizeof(double));
    pices_sha_add(&sha,p->ekappa+1,ne*sizeof(double));
    pices_sha_add(&sha,p->gp_k+8,ne*8*sizeof(double));
    pices_sha_add(&sha,p->gp_capacity+W70_NQ,ne*W70_NQ*sizeof(double));
    pices_sha_add(&sha,p->gp_fraction+W70_NQ*PHASE_TRANSITIONS,ne*W70_NQ*PHASE_TRANSITIONS*sizeof(double));
    pices_sha_add(&sha,diagnostics.trial+PD_NQ,ne*PD_NQ*sizeof(double));
    pices_sha_add(&sha,diagnostics.volume+1,ne*sizeof(double));
    pices_sha_add(&sha,totals,5*sizeof(double));
    pices_sha_end(&sha,out);
}

static void reference_load(struct All_variables *E,const double *old,double *rhs,
                           double *local,double totals[5])
{
    int a,b,e;
    heat_quadrature(E,old,HEAT_OPERATOR,NULL);
    heat_load(E,old,rhs,totals);
    for(e=1;e<=E->lmesh.nel;e++) for(a=1;a<=8;a++) {
        int i=e*8+a-1;
        if(local) local[i]=E->pices.element_source[i];
        for(b=1;b<=8;b++) {
            double d=E->pices.K[e*64+(a-1)*8+b-1]*old[E->ien[1][e].node[b]];
            rhs[E->ien[1][e].node[a]]-=d;
            if(local) local[i]-=d;
        }
    }
}
#endif

static void direct_stage(struct All_variables *E, const double *old, double *rhs,
                         double totals[5], double remaining)
{
    struct direct_load s={0};
    struct PICES_STATE *p=&E->pices;
    int ne=E->lmesh.nel,nn=E->lmesh.nno;
    double *saved=E->T[1],screen;
    int fallback;
#ifdef DIRECT_AUDIT
    double ref_totals[5],dt_ref,nodal=0,local=0;
    double *reference=array(E,nn+1),*cbf=p->p4 ? array(E,(ne+1)*8) : NULL;
    char ref_sha[65],sha[65];
    int i;
    PT_CALL("audit_matrix_reference",reference_load(E,old,reference,cbf,ref_totals));
    dt_ref=p->dt_heat;
    frozen_digest(E,ref_totals,ref_sha);
#else
    if(p->K) pices_fail(E,"direct EBA allocated a persistent heat matrix");
#endif
    s.rhs=rhs; s.totals=totals;
    s.adi=array(E,ne+1); s.visc=array(E,ne+1); s.raw=array(E,ne+1);
    E->T[1]=(double *)old;
    PT_CALL("thermal_heat_sources",thermal_heat_sources(E,1,s.adi,s.visc,s.raw));
    E->T[1]=saved;
    if(p->p4) memset(p->element_source,0,(ne+1)*8*sizeof(double));
    memset(rhs,0,(nn+1)*sizeof(double));
    memset(totals,0,5*sizeof(double));
    memset(diagnostics.trial,0,(ne+1)*PD_NQ*sizeof(double));
    memset(diagnostics.volume,0,(ne+1)*sizeof(double));
    PT_CALL("assemble",integrate_heat(E,old,HEAT_OPERATOR,NULL,&s));
    free(s.adi); free(s.visc); free(s.raw);
    screen=p->dt_heat;
    fallback=!p->no_diffusion && remaining>=screen*(1-1e-12);
    if(fallback) {
        PT_CALL("direct_exact_limit",direct_exact_limit(E));
    }
#ifdef DIRECT_AUDIT
    frozen_digest(E,totals,sha);
    if(strcmp(ref_sha,sha)) pices_fail(E,"frozen capacity, transport or source changed");
    for(i=1;i<=nn;i++) nodal=fmax(nodal,fabs(reference[i]-rhs[i]));
    if(cbf) for(i=8;i<(ne+1)*8;i++) local=fmax(local,fabs(cbf[i]-p->element_source[i]));
    if((fallback && p->dt_heat!=dt_ref) || (!fallback && remaining>dt_ref)
       || (screen>dt_ref && screen-dt_ref>1e-12*dt_ref)
       || !isfinite(nodal) || !isfinite(local) || nodal>1e-10 || local>1e-10)
        pices_fail(E,"direct RHS, CBF or timestep mismatch");
    fprintf(E->fp,"DIRECT_AUDIT step=%d elements=%d fallback=%d dt_ref=%.17g screen=%.17g remaining=%.17g abs=%.17g scaled=%.17g conservation=%.17g negative_work=%.17g rhs=%.17g cbf=%.17g frozen_equal=1\n",
            E->monitor.solution_cycles,ne,fallback,dt_ref,screen,remaining,s.max_abs,
            s.max_scaled,s.conservation,s.dissipation,nodal,local);
    free(reference);free(cbf);
#endif
}
