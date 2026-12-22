/* Supply known element loads distinct from the nodal phase comparator.
 * Both the production RHS and its work decomposition use these accessors. */
static double gp4_load[LEGACY_PHASE_TRANSITIONS][24], gp4_background[9];

const double *w70_force(struct All_variables *E,int e,int k)
{
    if(!pices_gp4_active(E) || e!=1 || k<0 || k>=LEGACY_PHASE_TRANSITIONS) abort();
    return gp4_load[k];
}

const double *w70_background(struct All_variables *E,int m)
{
    if(!pices_gp4_active(E) || m!=1) abort();
    return gp4_background;
}

int main(int argc,char **argv) {
    struct All_variables state={0},*E=&state;
    struct Npz_writer writer;
    int i,j,k,nz,mode=atoi(argv[2]);
    double raw[9],avg=0;
    MPI_Init(&argc,&argv);
    E->parallel.world=MPI_COMM_WORLD;
    MPI_Comm_rank(MPI_COMM_WORLD,&E->parallel.me);
    MPI_Comm_size(MPI_COMM_WORLD,&fixture_size);
    /* Replicated nodes, disjoint weighted element contributions. Rank zero
     * owns all equations; the other rank must skip duplicate dot products. */
    E->parallel.Skip_id[0][1]=calloc(25,sizeof(int));
    if(E->parallel.me) {
        E->parallel.Skip_neq[0][1]=24;
        for(i=1;i<=24;i++) E->parallel.Skip_id[0][1][i]=i-1;
    }
    E->parallel.nprocz=1; E->parallel.me_loc[3]=0;
    E->sphere.caps_per_proc=1;
    E->mesh.nsd=3; E->mesh.levmax=0; E->mesh.noz=2;
    E->lmesh.nno=8; E->lmesh.noz=2; E->lmesh.nel=1;
    E->lmesh.npno=1; E->lmesh.elz=1; E->lmesh.neq=24;
    E->lmesh.NEL[0]=1; E->lmesh.NPNO[0]=1; E->lmesh.NEQ[0]=24;
    E->control.eba_formulation=1; E->control.Atemp=4;
    E->control.pPv_enabled=mode==10 || mode==12;
    E->pices.enabled=E->pices.eba=(mode==11 || mode==12);
    E->control.disptn_number=mode==3 ? 0 : 2;
    /* Nonzero inv_gruneisen must not introduce ALA beta into EBA. */
    E->control.inv_gruneisen=7;
    E->monitor.solution_cycles=12; E->monitor.elapsed_time=0.125;
    E->fp=stdout; E->solver.exchange_id_d=exchange;
    E->ien[1]=calloc(2,sizeof(struct IEN)); E->IEN[0][1]=E->ien[1];
    E->id[1]=calloc(9,sizeof(struct ID)); E->ID[0][1]=E->id[1];
    E->elt_del[0][1]=calloc(2,sizeof(struct EG));
    E->node[1]=calloc(9,sizeof(unsigned int));
    E->U[1]=calloc(25,sizeof(double)); E->P[1]=calloc(2,sizeof(double));
    E->buoyancy[1]=calloc(9,sizeof(double));
    E->T[1]=calloc(9,sizeof(double)); E->EVi[1]=calloc(9,sizeof(float));
    E->eco[1]=calloc(2,sizeof(*E->eco[1])); E->eco[1][1].area=1.0/fixture_size;
    E->refstate.rho=calloc(3,sizeof(double));
    E->refstate.gravity=calloc(3,sizeof(double));
    E->refstate.thermal_expansivity=calloc(3,sizeof(double));
    E->boundary.nel=1; E->boundary.element[1]=calloc(2,sizeof(int));
    E->boundary.element[1][1]=1; E->P[1][1]=0.9;
    E->control.tracer=1; E->composition.ichemical_buoyancy=1;
    E->composition.ncomp=1;
    E->composition.buoyancy_ratio=calloc(1,sizeof(double));
    E->composition.buoyancy_ratio[0]=0.3;
    E->composition.comp_node[1]=calloc(1,sizeof(double *));
    E->composition.comp_node[1][0]=calloc(9,sizeof(double));
    for(nz=1;nz<=2;nz++) {
        E->refstate.rho[nz]=1.2; E->refstate.gravity[nz]=1.1;
        E->refstate.thermal_expansivity[nz]=0.8;
    }
    for(k=0;k<phase_change_count(E);k++) {
        E->control.phase[k].Ra=0.2*(k+1);
        E->phase_B[k][1]=calloc(9,sizeof(float));
    }
    for(i=1;i<=8;i++) {
        E->ien[1][1].node[i]=i; E->node[1][i]=VBX|VBY|VBZ;
        E->T[1][i]=0.1*i; E->composition.comp_node[1][0][i]=0.03*i;
        for(j=1;j<=3;j++) {
            int eq=(i-1)*3+j-1;
            E->id[1][i].doff[j]=eq; E->U[1][eq]=0.2+eq*0.01;
            E->elt_del[0][1][1].g[eq][0]=0.02*(eq+1)/fixture_size;
        }
        E->N.vpt[GNVINDEX(i,i)]=1; E->EVi[1][i]=2;
        raw[i]=4*1.2*0.8*E->T[1][i]-4*0.3*0.03*i;
        gp4_background[i]=raw[i];
        for(k=0;k<phase_change_count(E);k++) {
            E->phase_B[k][1][i]=0.05*(i+k);
            raw[i]-=E->control.phase[k].Ra*
                phase_change_density_fraction(E,k,1,i,E->phase_B[k][1][i]);
            if(k==pPv_PHASE_INDEX)
                gp4_background[i]-=(double)E->control.phase[k].Ra*E->phase_B[k][1][i];
        }
        gp4_background[i]*=1.1;
        raw[i]*=1.1; avg+=raw[i]/8;
    }
    for(i=1;i<=8;i++) E->buoyancy[1][i]=raw[i]-avg;
    if(mode==11 || mode==12) {
        double *bg[2]={NULL,gp4_background};
        remove_horiz_ave2(E,bg);
        for(k=0;k<LEGACY_PHASE_TRANSITIONS;k++)
            for(i=0;i<24;i++)
                gp4_load[k][i]=(k+1)*(2*i-23)/(256.0*fixture_size);
    }
    if(mode==1) E->node[1][1]&=~VBX;
    if(mode==4) E->P[1][1]+=1000;
    if(mode==5) {
        for(i=0;i<24;i++) E->U[1][i]=0;
    }
    if(mode==6 || mode==7) {
        E->control.qvis_mode=mode==6 ? 1 : 2;
        E->control.qvis_cohesion_pa=0.1;
        E->data.ref_viscosity=1.0; E->data.kappa0=1.0;
        E->data.radius_km=0.001;
        E->refstate.lithostatic_pressure_pa=calloc(3,sizeof(double));
    }
    if(mode==8 || mode==9) {
        double f[24];
        E->node[1][1]&=~VBX;
        get_elt_f(E,1,f,0,1);
        /* Solve the one free row including its nonzero prescribed neighbor. */
        E->control.augmented_Lagr=(mode==9);
        E->U[1][0]=(fixture_size*f[0]-0.02*E->P[1][1]+0.5*E->U[1][1])/(mode==9 ? 2.2 : 2.0);
    }
    if(mode!=2) write_eba_mechanical_power(E);
    /* Verify output uses the solve's metadata rather than the later state. */
    E->monitor.solution_cycles=13; E->monitor.elapsed_time=0.25;
    if(E->parallel.me==0 && (npz_open(&writer,argv[1]) || write_eba_power_npz(&writer,E)
       || npz_close(&writer))) return 2;
    MPI_Finalize(); return 0;
}
