/* Route B PIC advection + lumped FE heat solve. P3 EBA is opt-in.
 * Particle temperatures persist through migration and same-partition restart.
 * P4 adds one accepted-step TA and a cached material heat residual for CBF. */
#include <math.h>
#include <float.h>
#include <string.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "parsing.h"
#include "pices.h"
#include "pices_sha256.h"
#include "pices_volume_audit.h"
#include "pices_volume_control.h"
#include "pices_composition_volume.h"
#include "pices_benchmark.h"
#include "temperature_audit.h"
#include "phase_change.h"
#include "lith_age.h"
#include "pices_coverage_stats.h"
#include "Steinberger_nuref.h"
#include "m1_timing.h"
void thermal_heat_sources(struct All_variables *, int, double *, double *, double *);

void temperatures_conform_bcs(struct All_variables *);
void get_global_shape_fn();
#include "heat_gp4.h"
#define W85_PHASE_HEAT_HOOKS
#include "w85_phase.h"
#undef W85_PHASE_HEAT_HOOKS

/* One accepted-step snapshot feeds both text and NPZ diagnostics. Q arrays
 * are element-volume averages, time averaged over accepted heat substeps.
 * adi and phase follow the existing profile sink-positive convention. */
static double energy(struct All_variables *,const double *);
static struct Pices_diagnostics diagnostics;
const char *pices_diagnostic_names[PD_NVALUES]={
 "dt_nd","time_nd","energy_before_nd","energy_after_nd","remap_nd",
 "capacity_rebase_nd","heat_storage_nd","boundary_reaction_nd",
 "ta_storage_nd","reconciliation_nd","closure_residual_nd","heat_residual_nd",
 "particle_count_global","particle_Tmin_K","particle_Tmax_K","particle_Tmean_count_K",
 "grid_Tmin_K","grid_Tmax_K","energy_scale_J","source_scale_W_m3","internal_input_nd","adiabatic_sink_nd",
 "viscous_input_nd","phase_sink_nd","viscous_raw_nd"};
const struct Pices_diagnostics *pices_diagnostics(struct All_variables *E)
{ return E->pices.enabled ? &diagnostics : NULL; }
double pices_profile_source(struct All_variables *E,int element,int term)
{ return diagnostics.valid && diagnostics.step==E->monitor.solution_cycles ?
    diagnostics.q[element*PD_NQ+term] : NAN; }

void pices_fail(struct All_variables *E, const char *why)
{
    fprintf(stderr,"PICES_ERROR rank=%d step=%d: %s\n",
            E->parallel.me,E->monitor.solution_cycles,why);
    fflush(stderr);
    MPI_Abort(E->parallel.world, 72);
    abort();
}
int pices_temperature_valid(struct All_variables *E,double t)
{
    double kelvin=E->data.Ttop+E->data.ref_temperature*t;
    return isfinite(t) && isfinite(kelvin) && kelvin>=-1e-9;
}
static double *array(struct All_variables *E, size_t n)
{
    double *p=(double *)calloc(n,sizeof(double));
    if(!p) pices_fail(E,"allocation failed");
    return p;
}
static double reduce(struct All_variables *E, double v, MPI_Op op)
{
    double r; MPI_Allreduce(&v,&r,1,MPI_DOUBLE,op,E->parallel.world); return r;
}
static void exchange(struct All_variables *E, double *p)
{
    double *a[NCS]; a[1]=p; E->exchange_node_d(E,a,E->mesh.levmax);
}
static int fixed(struct All_variables *E,int n)
{ return (E->node[1][n] & (TBX|TBY|TBZ))!=0; }

#include "w85_reservoir.h"

/* wr.enabled depends only on the collectively agreed sampling interval. */
int pices_ulvz_sample_step(struct All_variables *E)
{
    return E->monitor.solution_cycles==0 || wr.enabled;
}

void pices_parameters(struct All_variables *E)
{
    char method[32],projection[32],volume_mode[32],volume_number[64],*volume_end;
    long volume_integer;int restart=0,post=0;
    input_string("energy_solver",method,"pg",E->parallel.me);
    if(strcmp(method,"pg") && strcmp(method,"pices"))
        pices_fail(E,"energy_solver must be pg or pices");
    E->pices.enabled=!strcmp(method,"pices");
    input_string("pices_projection",projection,"lumped",E->parallel.me);
    if(strcmp(projection,"lumped") && strcmp(projection,"bounded_consistent"))pices_fail(E,"unknown pices_projection");
    E->pices.consistent_projection=!strcmp(projection,"bounded_consistent");
    if(E->pices.consistent_projection && !E->pices.enabled)pices_fail(E,"pices_projection requires PICES");
    E->pices.initialized=0;
    E->pices.slot=-1;
    input_boolean("pices_test_no_diffusion",&E->pices.no_diffusion,"off",E->parallel.me);
    input_double("pices_cfl",&E->pices.cfl,"0.24",E->parallel.me);
    input_boolean("pices_directional_cfl",&E->pices.directional_cfl,"off",E->parallel.me);
    input_double("pices_max_timestep_Ma",&E->pices.max_timestep_Ma,"0.1",E->parallel.me);
    input_int("pices_max_substeps",&E->pices.max_substeps,"10000,1,1000000",E->parallel.me);
    input_boolean("pices_ta_before_heat",&E->pices.ta_before_heat,"off",E->parallel.me);
    input_boolean("pices_p4",&E->pices.p4,"off",E->parallel.me);
    input_boolean("pices_eba",&E->pices.eba,"off",E->parallel.me);
    input_boolean("pices_checkpoint",&E->pices.checkpoint,"off",E->parallel.me);
    input_string("pices_volume_mode",volume_mode,"off",E->parallel.me);
    if(strcmp(volume_mode,"off") && strcmp(volume_mode,"shadow") && strcmp(volume_mode,"active"))
        pices_fail(E,"pices_volume_mode must be off, shadow or active");
    E->pices.volume_mode=!strcmp(volume_mode,"active")?2:!strcmp(volume_mode,"shadow");
    E->pices.volume_slot=-1;E->pices.volume_initialized=0;
    memset(E->pices.volume_baseline,0,sizeof(E->pices.volume_baseline));
    memset(E->pices.volume_source,0,sizeof(E->pices.volume_source));
    /* The legacy numeric reader silently clamps bounds and accepts numeric
     * prefixes. These immutable experiment settings must fail closed. */
    input_string("pices_volume_hops",volume_number,"2",E->parallel.me);
    volume_integer=strtol(volume_number,&volume_end,10);
    while(*volume_end==' ' || *volume_end=='\t')volume_end++;
    if(volume_end==volume_number || *volume_end || volume_integer<1 || volume_integer>8)
        pices_fail(E,"pices_volume_hops must be an integer in [1, 8]");
    E->pices.volume_hops=(int)volume_integer;
    input_string("pices_volume_iterations",volume_number,"1000",E->parallel.me);
    volume_integer=strtol(volume_number,&volume_end,10);
    while(*volume_end==' ' || *volume_end=='\t')volume_end++;
    if(volume_end==volume_number || *volume_end || volume_integer<1 || volume_integer>100000)
        pices_fail(E,"pices_volume_iterations must be an integer in [1, 100000]");
    E->pices.volume_iterations=(int)volume_integer;
    input_string("pices_volume_tolerance",volume_number,"1e-12",E->parallel.me);
    E->pices.volume_tolerance=strtod(volume_number,&volume_end);
    while(*volume_end==' ' || *volume_end=='\t')volume_end++;
    if(volume_end==volume_number || *volume_end || !isfinite(E->pices.volume_tolerance) ||
       E->pices.volume_tolerance<=0 || E->pices.volume_tolerance>1e-8)
        pices_fail(E,"invalid composition-volume neighborhood, iterations or tolerance");
    if(E->pices.volume_mode && (!E->pices.enabled || !E->pices.eba))
        pices_fail(E,"composition-volume reconstruction requires EBA PICES");
    if(E->pices.ta_before_heat && (!E->pices.enabled || !E->pices.p4))
        pices_fail(E,"pre-heat TA requires PICES and pices_p4");
    if(E->pices.enabled) {
        input_boolean("restart",&restart,"off",E->parallel.me);
        input_boolean("post_processing",&post,"off",E->parallel.me);
        if((restart && !E->pices.checkpoint) || post) pices_fail(E,"restart requires pices_checkpoint=on; postprocessing unsupported");
    }
}

void pices_validate(struct All_variables *E)
{
    int i;
    if(!E->pices.enabled) return;
    const int ulvz = E->viscosity.ulvz_thickness_km > 0.;
    const int comp_visc = E->viscosity.CDEPV && E->control.tracer &&
        E->pices.p4 && E->pices.eba && E->composition.on &&
        E->composition.ichemical_buoyancy && E->composition.ibuoy_type==1 &&
        E->trace.nflavors==25 && E->composition.ncomp==24 &&
        E->control.kC_primordial_flavor==24 && E->viscosity.RHEOL==7 &&
        E->viscosity.FROM_SYSTEM && E->viscosity.update_allowed &&
        !E->viscosity.SDEPV && !E->viscosity.PDEPV && !E->viscosity.FREEZE &&
        !E->viscosity.channel && !E->viscosity.wedge &&
        !E->viscosity.weak_blobs && !E->viscosity.weak_zones;
    if(E->pices.p4 && (!E->pices.eba || (E->control.lith_age &&
       (!E->control.lith_age_asml || !E->control.lith_age_time || E->control.temperature_bound_adj))))
        pices_fail(E,"P4 requires P3 EBA and relaxed TA with time-dependent ages and no boundary adjustment");
    if(!isfinite(E->control.Q0) || !isfinite(E->control.disptn_number))
        pices_fail(E,"nonfinite EBA heating parameters");
    if(!isfinite(E->pices.max_timestep_Ma) || E->pices.max_timestep_Ma<=0)
        pices_fail(E,"pices_max_timestep_Ma must be finite and positive");
    if(!isfinite(E->pices.cfl) || E->pices.cfl<=0 || E->pices.cfl>0.5)
        pices_fail(E,"pices_cfl must be finite and in (0, 0.5]; larger values are unvalidated");
    if(E->pices.checkpoint) {
        if(pices_checkpoint_coupled(E) && !E->pices.p4)
            pices_fail(E,"coupled checkpoint requires P4 EBA heat state");
        if(E->composition.on && !E->pices.p4)
            pices_fail(E,"composition checkpoint requires P4 heat-state schema");
        if(!E->viscosity.update_allowed || !E->viscosity.FROM_SYSTEM ||
           (E->viscosity.RHEOL!=1 && !steinberger_is_family(E->viscosity.RHEOL)) || E->viscosity.SDEPV ||
           E->viscosity.PDEPV || (E->viscosity.CDEPV && !comp_visc) || E->viscosity.FREEZE ||
           E->viscosity.channel || E->viscosity.wedge || E->viscosity.weak_blobs || E->viscosity.weak_zones) {
            char why[512];
            snprintf(why,sizeof(why),
                     "checkpoint requires supported Newtonian rheology and viscosity rebuilds; "
                     "RHEOL=%d update_allowed=%d FROM_SYSTEM=%d SDEPV=%d PDEPV=%d "
                     "CDEPV=%d FREEZE=%d channel=%d wedge=%d weak_blobs=%d weak_zones=%d",
                     E->viscosity.RHEOL,E->viscosity.update_allowed,E->viscosity.FROM_SYSTEM,
                     E->viscosity.SDEPV,E->viscosity.PDEPV,E->viscosity.CDEPV,
                     E->viscosity.FREEZE,E->viscosity.channel,E->viscosity.wedge,
                     E->viscosity.weak_blobs,E->viscosity.weak_zones);
            pices_fail(E,why);
        }
        if(E->viscosity.RHEOL==1)for(i=0;i<E->viscosity.num_mat;i++)
            if(E->viscosity.N0[i]!=E->viscosity.N0[0] || E->viscosity.E[i]!=0 || E->viscosity.Z[i]!=0)
                pices_fail(E,"P2 checkpoint requires uniform temperature-independent viscosity");
    }
    if(E->composition.on && (!E->pices.eba || E->composition.ibuoy_type!=1 ||
       E->composition.ncomp!=E->trace.nflavors-1))
        pices_fail(E,"P8a supports EBA ratio composition");
    if(!isfinite(E->viscosity.ulvz_thickness_km) || E->viscosity.ulvz_thickness_km<0 ||
       (ulvz && (!E->pices.p4 || !E->pices.eba || !E->control.tracer ||
        !E->composition.on || !E->composition.ichemical_buoyancy ||
        E->trace.nflavors!=25 || E->control.kC_primordial_flavor!=24 ||
        E->trace.ic_method_for_flavors!=0 || E->trace.ic_method!=0)))
        pices_fail(E,"ulvz_thickness_km requires P4 EBA and 25 layered ratio flavors with primordial 24");
    if(E->control.ulvz_k_W_mK!=0 && (!ulvz || !(E->control.ulvz_k_W_mK>0) ||
       !isfinite(E->control.ulvz_k_W_mK) || E->control.kC_ratio!=1 ||
       !(E->data.k0>0) || !isfinite(E->data.k0)))
        pices_fail(E,"ulvz_k_W_mK requires C21, a positive SI conductivity, k0>0 and kC_ratio=1");
    if(E->viscosity.CDEPV && !comp_visc)
        pices_fail(E,"PICES CDEPV requires P4 EBA Vis7, VISC_UPDATE and 25 ratio flavors");
    if(E->viscosity.cdepv_element && !comp_visc)
        pices_fail(E,"cdepv_element requires PICES CDEPV");
    if(comp_visc) {
        for(i=0;i<25;i++) {
            double factor_log=E->viscosity.cdepv_ff[i];
            if(!isfinite(factor_log) || (factor_log!=0 && i!=24 && !(i==21 && ulvz)))
                pices_fail(E,"PICES cdepv_ff must be 1 except C24 and enabled C21");
        }
    }
    if(E->viscosity.ulvz_visc_min!=0 && (!ulvz || !comp_visc || !E->viscosity.MIN ||
       !isfinite(E->viscosity.ulvz_visc_min) || !(E->viscosity.ulvz_visc_min>0) ||
       !((float)E->viscosity.ulvz_visc_min>0) || !isfinite(E->viscosity.min_value) ||
       E->viscosity.ulvz_visc_min>E->viscosity.min_value))
        pices_fail(E,"ulvz_visc_min requires C21, CDEPV and 0 < local minimum <= visc_min");
    if(E->trace.reclassify_flavors && (E->trace.nflavors!=25 ||
       E->control.kC_primordial_flavor!=24 || !E->composition.on ||
       !E->pices.p4 || !E->control.lith_age))
        pices_fail(E,"P8a reclassification requires 25 flavors, primordial 24 and P4 age forcing");
    if(E->control.vbcs_file && (!E->pices.eba || E->mesh.topvbc!=1 || E->data.timedir!=1 || E->control.remove_rigid_rotation))
        pices_fail(E,"P8b plate forcing requires forward EBA, prescribed top velocities and remove_rigid_rotation=off");
    if(E->pices.max_substeps<1 || E->pices.max_substeps>1000000 ||
       E->trace.itperel<1 ||
       (strcmp(E->output.format,"ascii") && strcmp(E->output.format,"ascii-gz")) ||
       E->control.ala_pressure_buoyancy)
        pices_fail(E,"P1 requires positive tracer density, valid substep limit, ascii/ascii-gz and BA/EBA");
    if(E->sphere.caps!=12 || E->sphere.caps_per_proc!=1 || !E->control.tracer)
        pices_fail(E,"P1 requires full sphere, one cap per rank, tracer=on");
    if((E->control.restart && !E->pices.checkpoint) || E->control.post_p || E->control.stokes ||
       E->control.pseudo_free_surf || (E->control.lith_age && !E->pices.p4) ||
       E->control.mat_control || E->trace.ic_method!=0)
        pices_fail(E,"unsupported P1 restart/forcing/composition/tracer initialization");
    if(E->control.tracer_enriched || (E->pices.eba && !E->control.eba_formulation))
        pices_fail(E,"PICES requires EBA and no enriched heating");
    if(!E->pices.eba && (E->control.Q0!=0 || E->control.disptn_number!=0))
        pices_fail(E,"P1 requires Q0=0, Di=0 and no enriched heating");
    for(i=0;!E->pices.eba && i<phase_change_count(E);i++)
        if(phase_change_entropy(E,i)!=0 || E->control.phase[i].density_jump!=0)
            pices_fail(E,"P1 phase transitions are unsupported");
    if(!E->pices.eba && E->control.pPv_enabled)
        pices_fail(E,"pPv requires PICES EBA physics");
    if(E->advection.filter_temperature || !E->advection.ADVECTION ||
       !isfinite(E->advection.fixed_timestep) || E->advection.fixed_timestep<0 || E->mesh.toptbc!=1 || E->mesh.bottbc!=1)
        pices_fail(E,"PICES requires nonnegative fixed dt, ADV=on, no filter, radial Dirichlet");
    if((!E->pices.p4 && (E->output.CBF_frequency!=0 || E->output.output_q_surf_CBF || E->output.output_q_botm_CBF)) || E->output.write_q_files)
        pices_fail(E,"P1 legacy CBF/heat-flux output is unsupported");
    if(!E->pices.eba && (E->control.kT_exponent!=0 || E->control.kC_ratio!=1 ||
       E->control.kd_upper_linear!=0 || E->control.kd_upper_quadratic!=0 ||
       E->control.kd_lower_linear!=0 || E->control.kd_lower_quadratic!=0 ||
       E->control.kd_upper_prefactor!=E->control.kd_lower_prefactor))
        pices_fail(E,"P1 requires spatially constant conductivity");
    for(i=0;i<E->convection.heat_sources.number;i++)
        if(E->convection.heat_sources.Q[i]!=0) pices_fail(E,"P1 radiogenic sources unsupported");
}

/* Split the existing PG latent term, retaining physical radial velocity. */
static void phase_coefficients(struct All_variables *E,int e,int g,
    const struct Shape_function_dx *dx,double inverse_r,double t,double rho,
    double cp,double *capacity,double *pressure,double *fractions)
{
    int a,j,n,nz; double rg=0,drg=0,ur=0;
    *capacity=rho*cp; if(pressure)*pressure=0;
    for(j=0;j<PHASE_TRANSITIONS;j++) fractions[j]=0.0;
    for(a=1;a<=8;a++) {
        double N=E->N.vpt[GNVINDEX(a,g)];
        n=E->ien[1][e].node[a];nz=(n-1)%E->lmesh.noz+1;
        rg+=E->refstate.rho[nz]*E->refstate.gravity[nz]*N;
        drg+=E->refstate.rho[nz]*E->refstate.gravity[nz]*dx->vpt[GNVXINDEX(2,a,g)];
        if(pressure)ur+=E->sphere.cap[1].V[3][n]*N;
    }
    for(j=0;j<phase_change_count(E);j++) {
        double q,x,dT,dr,entropy=phase_change_entropy(E,j);
        const struct Phase_transition *phase=&E->control.phase[j];
        phase_change_state(phase,E->sphere.ro-1/inverse_r,t,1,rg,drg,&q,&x,&dT,&dr);
        fractions[j]=x;
        if(entropy!=0) {
            *capacity+=rho*(t+E->control.surface_temp)*entropy*dT;
            if(pressure)*pressure-=rho*(t+E->control.surface_temp)*entropy*dr*ur;
        }
    }
    if(!isfinite(*capacity) || !(*capacity>0) || (pressure && !isfinite(*pressure)))
        pices_fail(E,"nonpositive/nonfinite effective phase capacity or pressure source");
}

#include "w85_sampling.h"

/* The PICES mesh and the benchmark length scale are fixed for a run.
 * A fresh start and a same-partition restore both allocate their own cache.
 * The subgrid scale never changes the physical edges used by the CFL. */
static void cache_heat_geometry(struct All_variables *E)
{
    struct PICES_STATE *p=&E->pices;
    double edge=DBL_MAX,scale=p5_length_scale();
    int e,d,q,a;
    static const int edges[3][4][2]={{{1,2},{4,3},{5,6},{8,7}},
                                   {{1,4},{2,3},{5,8},{6,7}},
                                   {{1,5},{2,6},{3,7},{4,8}}};
    for(e=1;e<=E->lmesh.nel;e++) {
        p->cfl_edge[e]=DBL_MAX;
        p->length[e]=DBL_MAX;
        for(d=0;d<3;d++) {
            double rms=0;
            for(q=0;q<4;q++) {
                double l2=0;
                int n1=E->ien[1][e].node[edges[d][q][0]],n2=E->ien[1][e].node[edges[d][q][1]];
                for(a=1;a<=3;a++) { double v=E->x[1][a][n1]-E->x[1][a][n2]; l2+=v*v; }
                if(!(l2>0) || !isfinite(l2)) pices_fail(E,"invalid physical edge length");
                rms+=l2/4; if(sqrt(l2)<edge) edge=sqrt(l2);
                p->cfl_edge[e]=fmin(p->cfl_edge[e],sqrt(l2));
            }
            if(sqrt(rms)<p->length[e]) p->length[e]=sqrt(rms);
        }
        if(scale!=1)p->length[e]*=scale;
    }
    p->min_edge=reduce(E,edge,MPI_MIN);
}

enum heat_pass { HEAT_OPERATOR, HEAT_REBASE, HEAT_TRIAL };

struct heat_trial {
    double capacity_ratio, k_ratio, phase_ratio;
    int capacity_gp, k_gp;
};

/* Compare one candidate point with the frozen point. Density-only pPv
 * contributes to buoyancy but must not shorten the thermal substep. */
static double phase_fraction_change(struct All_variables *E,const double *current,
                                    const double *previous,int gp)
{
    int j;
    double change=0.0;
    for(j=0;j<phase_change_count(E);j++)
        if(phase_change_thermal_active(E,j))
            change=fmax(change,fabs(current[j]-previous[gp*PHASE_TRANSITIONS+j])/.05);
    return change;
}

static void check_phase_trial(struct All_variables *E,struct heat_trial *trial,int gp,
                           double capacity,const double *fractions)
{
    const struct PICES_STATE *p=&E->pices;
    double dc=fabs(capacity/p->gp_capacity[gp]-1)/.1;
    double dx=phase_fraction_change(E,fractions,p->gp_fraction,gp);
    if(dc>trial->capacity_ratio) {trial->capacity_ratio=dc;trial->capacity_gp=gp;}
    trial->phase_ratio=fmax(trial->phase_ratio,dx);
}

/* P1 caches matrices. EBA directly evaluates the frozen operator action.
 * The accumulated element absolute row sums bound the assembled |A| rows:
 * shared physical elements occur once; opposite-signed entries may cancel
 * after assembly, so this bound is conservative rather than an equality. */
#include "direct_heat.h"

static void integrate_heat(struct All_variables *E,const double *field,
                           enum heat_pass pass,struct heat_trial *trial,
                           struct direct_load *load)
{
    struct Shape_function GN;
    struct Shape_function_dx dx;
    struct Shape_function_dA omega;
    double rtf[4][9],tg[9],rho[9],cp[9],k[9],kap[9],grad[9][3];
    double lo[3]={DBL_MAX,DBL_MAX,DBL_MAX},hi[3]={0,0,0};
    double bound=0,local_fraction[PHASE_TRANSITIONS];
    int e,a,b,g,d,n;
    const int full=pass==HEAT_OPERATOR;
    struct PICES_STATE *p=&E->pices;
    if(!full && (!p->eba || !p->mass || (pass==HEAT_TRIAL && !trial)))
        pices_fail(E,"invalid EBA heat quadrature state");
    if(full) {
        if(!load && p->K) memset(p->K,0,(E->lmesh.nel+1)*64*sizeof(double));
        memset(p->mass,0,(E->lmesh.nno+1)*sizeof(double));
        memset(p->rate,0,(E->lmesh.nno+1)*sizeof(double));
    }
    if(pass!=HEAT_TRIAL)memset(p->emass,0,(E->lmesh.nel+1)*8*sizeof(double));
    for(e=1;e<=E->lmesh.nel;e++) {
        double scratch[64], t[9], diffusion[9]={0}, upper[9]={0}, internal=0;
        double *ke=p->K ? p->K+e*64 : scratch;
        if(full && !load && !p->K) memset(scratch,0,sizeof(scratch));
        if(load) {
            int z=(e-1)%E->lmesh.elz+1;
            internal=.5*(E->refstate.rho[z]+E->refstate.rho[z+1])*composition_heating(E,1,e);
            for(a=1;a<=8;a++) t[a]=field[E->ien[1][e].node[a]];
        }
        if(full)p->ekappa[e]=0;
        get_global_shape_fn(E,e,&GN,&dx,&omega,0,1,rtf,E->mesh.levmax,1);
        for(g=1;g<=8;g++) {
            tg[g]=0;
            for(a=1;a<=8;a++) tg[g]+=E->N.vpt[GNVINDEX(a,g)]*field[E->ien[1][e].node[a]];
        }
        w85_transport(E,e,&omega,rtf,field,tg,rho,cp,k,kap,load!=NULL);
        for(g=1;g<=8;g++) {
            double w=omega.vpt[g]*g_point[g].weight[2];
            double props[3]={rho[g],cp[g],k[g]};
            double capacity=rho[g]*cp[g];
            int idx=e*8+g-1;
            /* GP2 phase capacity enters subgrid diffusivity only. */
            if(full && p->eba)
                phase_coefficients(E,e,g,&dx,rtf[3][g],tg[g],rho[g],cp[g],&capacity,NULL,local_fraction);
            if(!isfinite(k[g]) || !(k[g]>0) || !isfinite(capacity) || !(capacity>0))
                pices_fail(E,"nonpositive conductivity/effective capacity");
            if(!isfinite(w) || !(w>0)) pices_fail(E,"nonpositive element quadrature");
            if(pass==HEAT_TRIAL) {
                double dk=fabs(k[g]/p->gp_k[idx]-1)/.1;
                if(dk>trial->k_ratio) {trial->k_ratio=dk;trial->k_gp=idx;}
                continue;
            }
            /* Rebase the element ledger without building a nodal operator.
             * The step-entry reservoir also needs k on the current field. */
            p->gp_k[idx]=k[g];
            if(!full) {
                for(a=1;a<=8;a++) {
                    double mass=w*rho[g]*cp[g]*E->N.vpt[GNVINDEX(a,g)];
                    p->emass[e*8+a-1]+=mass;
                }
                continue;
            }
            if(!p->no_diffusion && k[g]/capacity>p->ekappa[e]) p->ekappa[e]=k[g]/capacity;
            for(d=0;d<3;d++) { if(props[d]<lo[d]) lo[d]=props[d]; if(props[d]>hi[d]) hi[d]=props[d]; }
            if(p->no_diffusion) k[g]=0;
            for(a=1;a<=8;a++) {
                double mass=w*rho[g]*cp[g]*E->N.vpt[GNVINDEX(a,g)];
                n=E->ien[1][e].node[a]; p->mass[n]+=mass; p->emass[e*8+a-1]+=mass;
                grad[a][0]=dx.vpt[GNVXINDEX(0,a,g)]*rtf[3][g];
                grad[a][1]=dx.vpt[GNVXINDEX(1,a,g)]*rtf[3][g]/sin(rtf[1][g]);
                grad[a][2]=dx.vpt[GNVXINDEX(2,a,g)];
            }
            if(load) {
                direct_source(E,load,e,g,w,internal);
                if(!p->no_diffusion) direct_gradient(grad,t,w*k[g],diffusion,upper);
            } else {
                for(a=1;a<=8;a++) for(b=1;b<=8;b++)
                    for(d=0;d<3;d++) ke[(a-1)*8+b-1]+=w*k[g]*grad[a][d]*grad[b][d];
            }
        }
        if(p->eba) {
            int q,j;
            for(q=1;q<=W70_NQ;q++) {
                struct W70HeatPoint gp;
                const int idx=e*W70_NQ+q-1;
                double extra=0.;
                w70_eval_heat(E,e,q,&omega,rtf,field,&gp,load!=NULL);
                if(pass==HEAT_TRIAL) {
                    check_phase_trial(E,trial,idx,gp.capacity,gp.X);
                    continue;
                }
                if(full) {
                    p->gp_capacity[idx]=gp.capacity;
                    for(j=0;j<PHASE_TRANSITIONS;j++)
                        p->gp_fraction[idx*PHASE_TRANSITIONS+j]=gp.X[j];
                }
                for(j=0;j<PHASE_TRANSITIONS;j++) extra+=gp.C[j];
                for(a=1;a<=8;a++) {
                    const double m=gp.vol*gp.N[a]*extra;
                    p->emass[e*8+a-1]+=m;
                    if(full) p->mass[E->ien[1][e].node[a]]+=m;
                }
                if(load) {
                    const double input=gp.vol*gp.pressure;
                    diagnostics.trial[e*PD_NQ+PD_PHASE]-=input;
                    load->totals[3]+=input;
                    for(a=1;a<=8;a++) {
                        const double term=input*gp.N[a];
                        load->rhs[E->ien[1][e].node[a]]+=term;
                        if(p->p4) p->element_source[e*8+a-1]+=term;
                    }
                }
            }
        }
        if(load) {
#ifdef DIRECT_AUDIT
            direct_check_element(E,load,e,t,diffusion,upper);
#endif
            for(a=1;a<=8;a++) {
                n=E->ien[1][e].node[a];
                p->rate[n]+=upper[a];
                load->rhs[n]-=diffusion[a];
                /* Store the full local load, before any MPI exchange. */
                if(p->p4) p->element_source[e*8+a-1]-=diffusion[a];
            }
        } else if(full) {
            for(a=1;a<=8;a++) for(b=1;b<=8;b++)
                p->rate[E->ien[1][e].node[a]]+=fabs(ke[(a-1)*8+b-1]);
        }
    }
    if(load && E->parallel.me==0) {
        static int announced=0;
        if(!announced) {
            fprintf(E->fp,"W70_HEAT phase=410,520,660 rule=2x2x4 pressure=16 latent_mass=16 capacity_check=16 delta_X_check=16 sensible=8 k=8 pPv_entropy=%.17g\n",
                    E->control.pPv_enabled?phase_change_entropy(E,pPv_PHASE_INDEX):0.);
            fprintf(E->fp,"W70_P4_DIRECT phase_points=%d transport_points=8 source=single_pass\n",W70_NQ);
            fflush(E->fp);announced=1;
        }
    }
    if(!full)return;
    for(d=0;d<3;d++) {
        lo[d]=reduce(E,lo[d],MPI_MIN); hi[d]=reduce(E,hi[d],MPI_MAX);
        if(!isfinite(hi[d]) || hi[d]<=0 || (!p->eba && fabs(hi[d]-lo[d])>1e-10*hi[d]))
            pices_fail(E,"P1 requires constant positive rho, Cp and conductivity");
    }
    p->kappa=p->no_diffusion ? 0 : lo[2]/(lo[0]*lo[1]);
    exchange(E,p->mass); exchange(E,p->rate);
    for(n=1;n<=E->lmesh.nno;n++) {
        if(!(p->mass[n]>0) || !isfinite(p->mass[n])) pices_fail(E,"nonpositive lumped capacity");
        if(!isfinite(p->rate[n])) pices_fail(E,"invalid diffusion row bound");
        if(!fixed(E,n) && p->rate[n]/p->mass[n]>bound) bound=p->rate[n]/p->mass[n];
    }
    bound=reduce(E,bound,MPI_MAX);
    if(!isfinite(bound)) pices_fail(E,"nonfinite diffusion stability bound");
    p->dt_heat=bound>0 ? .8/bound : DBL_MAX;
}

static void heat_quadrature(struct All_variables *E,const double *field,
                            enum heat_pass pass,struct heat_trial *trial)
{
    integrate_heat(E,field,pass,trial,NULL);
}

static void assemble(struct All_variables *E,const double *field)
{
    struct PICES_STATE *p=&E->pices;
    pt_push("assemble");
    if(!p->mass) {
#ifdef DIRECT_AUDIT
        p->K=array(E,(E->lmesh.nel+1)*64);
#else
        if(!p->eba) p->K=array(E,(E->lmesh.nel+1)*64);
#endif
        p->emass=array(E,(E->lmesh.nel+1)*8);
        p->mass=array(E,E->lmesh.nno+1); p->rate=array(E,E->lmesh.nno+1);
        p->cfl_edge=array(E,E->lmesh.nel+1);
        p->length=array(E,E->lmesh.nel+1);p->ekappa=array(E,E->lmesh.nel+1);
        cache_heat_geometry(E);
        p->gp_capacity=array(E,(E->lmesh.nel+1)*W70_NQ);
        p->gp_k=array(E,(E->lmesh.nel+1)*8);
        p->gp_fraction=array(E,(E->lmesh.nel+1)*W70_NQ*PHASE_TRANSITIONS);
    }
    if(p->p4) {
        if(!p->heat_residual)p->heat_residual=array(E,(E->lmesh.nel+1)*8);
        if(!p->element_source)p->element_source=array(E,(E->lmesh.nel+1)*8);
    }
    heat_quadrature(E,field,HEAT_OPERATOR,NULL);
    pt_pop();
}


#ifdef DIRECT_AUDIT
/* Element heating follows the established EBA quadrature convention. The
 * shared source routines use actual velocity; only their temperature view is
 * switched to the frozen heat-stage field. No legacy CBF residual is called. */
static void heat_load_timed_impl(struct All_variables *E,const double *field,double *load,double totals[5])
{
    int e,a,g,z,n; struct Shape_function GN;struct Shape_function_dx dx;
    struct Shape_function_dA omega; double rtf[4][9],tg[9],rho[9],cp[9],k[9],kap[9];
    double *adi=array(E,E->lmesh.nel+1),*visc=array(E,E->lmesh.nel+1),*raw=array(E,E->lmesh.nel+1),*save=E->T[1];
    E->T[1]=(double *)field;PT_CALL("thermal_heat_sources",thermal_heat_sources(E,1,adi,visc,raw));E->T[1]=save;
    if(E->pices.p4)memset(E->pices.element_source,0,(E->lmesh.nel+1)*8*sizeof(double));
    memset(load,0,(E->lmesh.nno+1)*sizeof(double));memset(totals,0,5*sizeof(double));
    memset(diagnostics.trial,0,(E->lmesh.nel+1)*PD_NQ*sizeof(double));
    memset(diagnostics.volume,0,(E->lmesh.nel+1)*sizeof(double));
    for(e=1;e<=E->lmesh.nel;e++) {
        get_global_shape_fn(E,e,&GN,&dx,&omega,0,1,rtf,E->mesh.levmax,1);
        z=(e-1)%E->lmesh.elz+1;
        for(g=1;g<=8;g++) { tg[g]=0;for(a=1;a<=8;a++) tg[g]+=E->N.vpt[GNVINDEX(a,g)]*field[E->ien[1][e].node[a]]; }
        w85_transport(E,e,&omega,rtf,field,tg,rho,cp,k,kap,1);
        for(g=1;g<=8;g++) {
            double w=omega.vpt[g]*g_point[g].weight[2];
            double internal=.5*(E->refstate.rho[z]+E->refstate.rho[z+1])*composition_heating(E,1,e);
            diagnostics.volume[e]+=w;
            diagnostics.trial[e*PD_NQ+PD_INTERNAL]+=w*internal;
            diagnostics.trial[e*PD_NQ+PD_ADI]+=w*adi[e];
            diagnostics.trial[e*PD_NQ+PD_VISC]+=w*visc[e];
            diagnostics.trial[e*PD_NQ+PD_RAW]+=w*raw[e];
            totals[0]+=w*internal;totals[1]-=w*adi[e];totals[2]+=w*visc[e];totals[4]+=w*raw[e];
            for(a=1;a<=8;a++) {n=E->ien[1][e].node[a];load[n]+=w*E->N.vpt[GNVINDEX(a,g)]*(internal-adi[e]+visc[e]);
                if(E->pices.p4)E->pices.element_source[e*8+a-1]+=w*E->N.vpt[GNVINDEX(a,g)]*(internal-adi[e]+visc[e]);}
        }
        for(g=1;g<=W70_NQ;g++) {
            struct W70HeatPoint gp;
            double input;
            w70_heat_point(E,e,g,&omega,rtf,field,&gp);
            input=gp.vol*gp.pressure;
            totals[3]+=input;
            diagnostics.trial[e*PD_NQ+PD_PHASE]-=input;
            for(a=1;a<=8;a++) {
                double term=input*gp.N[a];
                load[E->ien[1][e].node[a]]+=term;
                if(E->pices.p4)E->pices.element_source[e*8+a-1]+=term;
            }
        }
    }
    free(adi);free(visc);free(raw);
}

static void heat_load(struct All_variables *E,const double *field,double *load,double totals[5])
{
 pt_push("heat_load");
 heat_load_timed_impl(E,field,load,totals);
 pt_pop();
}


#endif
#include "direct_stage.h"

/* Trial updates never modify Tp. Each retry starts from the same frozen
 * coefficients; coefficients are rebuilt for the next accepted substep. */
static double eba_heat_stage_timed_impl(struct All_variables *E,double *g,const double *old,
    double *rhs,double remaining,double ledger[7])
{
    int e,a,n,j,attempt,nn=E->lmesh.nno;
    double ds,maxrate=0,change,totals[5],storage=0,boundary=0;
    double pt_local_rate=0;
    int pt_node=0;
    double energy_old_mass=energy(E,old);
    PT_CALL("frozen_assembly",direct_stage(E,old,rhs,totals,remaining));
    diagnostics.values[PD_REBASE]+=energy(E,old)-energy_old_mass;
    PT_CALL("rhs_exchange",exchange(E,rhs));
    for(n=1;n<=nn;n++) if(!fixed(E,n)) {
        double rate=fabs(rhs[n]/E->pices.mass[n]);
        if(!isfinite(rate)) pices_fail(E,"nonfinite heat/source rate");
        if(rate>maxrate){maxrate=rate;if(pt_active)pt_node=n;}
    }
    pt_local_rate=maxrate;
    maxrate=reduce(E,maxrate,MPI_MAX);ds=fmin(remaining,E->pices.dt_heat);
    if(maxrate>0)ds=fmin(ds,.01/maxrate);
    for(attempt=0;attempt<50;attempt++) {
        struct heat_trial trial={0};
        int pt_invalid;
        change=0;
        for(n=1;n<=nn;n++) {
            g[n]=fixed(E,n)?old[n]:old[n]+ds*rhs[n]/E->pices.mass[n];
            if(!pices_temperature_valid(E,g[n]))change=DBL_MAX;
        }
        pt_invalid=(change!=0);
        change=reduce(E,change,MPI_MAX);
        if(change==0) {
            /* Never overwrite the frozen operator, including on a retry.
             * Storage, boundary reactions, CBF and Tp all use this state. */
            PT_CALL("trial_gp",heat_quadrature(E,g,HEAT_TRIAL,&trial));
            change=fmax(trial.capacity_ratio,fmax(trial.k_ratio,trial.phase_ratio));
            change=reduce(E,change,MPI_MAX);
        }
        if(pt_active)fprintf(pt_heat,"{\"step\":%d,\"rank\":%d,\"attempt\":%d,\"remaining\":%.17g,\"ds\":%.17g,\"dt_heat\":%.17g,\"maxrate_global\":%.17g,\"maxrate_local\":%.17g,\"rate_node\":%d,\"capacity_ratio_local\":%.17g,\"capacity_gp\":%d,\"k_ratio_local\":%.17g,\"k_gp\":%d,\"phase_ratio_local\":%.17g,\"invalid_local\":%d,\"accepted\":%d}\n",E->monitor.solution_cycles,E->parallel.me,attempt,remaining,ds,E->pices.dt_heat,maxrate,pt_local_rate,pt_node,trial.capacity_ratio,trial.capacity_gp,trial.k_ratio,trial.k_gp,trial.phase_ratio,pt_invalid,change<=1);
        if(change<=1)break;
        ds*=.5;
    }
    if(attempt==50 || !(ds>0) || remaining-ds==remaining) pices_fail(E,"heat/source adaptation stalled");
    for(e=1;e<=E->lmesh.nel;e++) for(a=1;a<=8;a++) {
        n=E->ien[1][e].node[a];storage+=E->pices.emass[e*8+a-1]*(g[n]-old[n]);
        if(fixed(E,n))boundary-=ds*E->pices.emass[e*8+a-1]/E->pices.mass[n]*rhs[n];
        if(E->pices.p4) {
            double residual=E->pices.element_source[e*8+a-1];
            E->pices.heat_residual[e*8+a-1]+=(ds*residual-E->pices.emass[e*8+a-1]*(g[n]-old[n]))/E->advection.timestep;
        }
    }
    for(e=1;e<=E->lmesh.nel;e++)for(j=0;j<PD_TA;j++)
        diagnostics.q[e*PD_NQ+j]+=ds*diagnostics.trial[e*PD_NQ+j];
    ledger[6]+=ds*totals[4];ledger[0]+=storage;
    for(j=0;j<4;j++)ledger[j+1]+=ds*totals[j];
    /* Boundary reaction closes the frozen-capacity FE ledger. It is not CBF. */
    ledger[5]+=boundary;
    PT_CALL("reservoir_audit",w85_res_heat(E,old,g,rhs,ds));
    return ds;
}

static double eba_heat_stage(struct All_variables *E,double *g,const double *old,
    double *rhs,double remaining,double ledger[7])
{
 double result;
 pt_push("eba_heat_stage");
 result=eba_heat_stage_timed_impl(E,g,old,rhs,remaining,ledger);
 pt_pop();
 return result;
}


static double interp(const int *nodes,const double *w,const double *field)
{ int a; double t=0; for(a=1;a<=8;a++) t+=w[a]*field[nodes[a]]; return t; }

/* P maps either absolute Tp or a supplied, nonpersistent particle increment.
 * fallback is the current grid temperature for absolute maps, NULL for signed
 * increments. Zero support retains that temperature (reference PICES policy)
 * or contributes zero increment; it never fabricates particle support. */
static void project_timed_impl(struct All_variables *E,const double *values,double *out,int boundary,const double *fallback)
{
    int p,a,n,nodes[9],e; double w[9];
    if(E->pices.consistent_projection){pices_consistent_project(E,values,out,boundary);return;}
    double *den=array(E,E->lmesh.nno+1);
    /* TA may project in-place onto E->T: preserve prescribed values before
     * clearing the accumulation buffer. */
    double *boundary_values=E->T[1],*saved_boundary=NULL;
    if(boundary && out==boundary_values) {
        saved_boundary=array(E,E->lmesh.nno+1);
        memcpy(saved_boundary,boundary_values,(E->lmesh.nno+1)*sizeof(double));
        boundary_values=saved_boundary;
    }
    int *covered=(int *)calloc(E->lmesh.nel+1,sizeof(int));
    double *saved_fallback=NULL;
    if(fallback==out) {
        if(saved_boundary) fallback=saved_boundary;
        else {
            saved_fallback=array(E,E->lmesh.nno+1);
            memcpy(saved_fallback,fallback,(E->lmesh.nno+1)*sizeof(double));
            fallback=saved_fallback;
        }
    }
    int empty=0,zero=0,zero_free=0,first_zero=0;
    if(!covered) pices_fail(E,"allocation failed");
    memset(out,0,(E->lmesh.nno+1)*sizeof(double));
    for(p=1;p<=E->trace.ntracers[1];p++) {
        tracer_temperature_weights(E,1,p,nodes,w);
        e=E->trace.ielement[1][p]; covered[e]++;
        for(a=1;a<=8;a++) { n=nodes[a]; den[n]+=w[a]; out[n]+=w[a]*values[p]; }
    }
    for(e=1;e<=E->lmesh.nel;e++) if(!covered[e]) empty++;
    exchange(E,out); exchange(E,den);
    for(n=1;n<=E->lmesh.nno;n++) {
        if(!isfinite(den[n]) || !isfinite(out[n])) pices_fail(E,"nonfinite projection");
        if(den[n]<0) pices_fail(E,"negative particle projection weight");
        if(den[n]==0) {
            if(fixed(E,n)) zero++;
            else {zero_free++;if(!first_zero)first_zero=n;}
            out[n]=fallback?fallback[n]:0;
            if(fallback && !pices_temperature_valid(E,out[n]))
                pices_fail(E,"invalid zero-coverage fallback temperature");
        } else out[n]/=den[n];
        if(boundary && fixed(E,n)) out[n]=boundary_values[n];
    }
    if(boundary) fprintf(E->fp,"PICES_COVERAGE step=%d empty_elements=%d zero_boundary_nodes=%d zero_free_nodes=%d policy=retain_grid_zero_increment_v1 scope=rank_local\n",E->monitor.solution_cycles,empty,zero,zero_free);
    if(zero_free && fallback) fprintf(E->fp,"PICES_UNCOVERED step=%d rank=%d nodes=%d first_node=%d theta=%.17g phi=%.17g radius=%.17g retained_T_nd=%.17g policy=retain_grid_zero_increment_v1\n",E->monitor.solution_cycles,E->parallel.me,zero_free,first_zero,E->sx[1][1][first_zero],E->sx[1][2][first_zero],E->sx[1][3][first_zero],out[first_zero]);
    free(saved_fallback); free(saved_boundary); free(den); free(covered);
}

static void project(struct All_variables *E,const double *values,double *out,int boundary,const double *fallback)
{
 pt_push("project");
 project_timed_impl(E,values,out,boundary,fallback);
 pt_pop();
}


static double energy(struct All_variables *E,const double *field)
{
    int e,a;double s=0;
    for(e=1;e<=E->lmesh.nel;e++) for(a=1;a<=8;a++)
        s+=E->pices.emass[e*8+a-1]*field[E->ien[1][e].node[a]];
    return reduce(E,s,MPI_SUM);
}
/* Convex interpolation of the nodal reaction operator, not of a grid
 * temperature increment. For constant alpha this is exactly the same
 * exponential relaxation applied to Tp. No particle temperature clipping. */
static void ta_particle_depth_reaction(struct All_variables *E,int cap,
                                      const int *nodes,const double *w,
                                      double depth,double *fraction,double *source)
{
    int a;
    *fraction=0;*source=0;
    for(a=1;a<=8;a++) {
        double alpha,target,f;
        if(w[a]==0)continue;
        lith_age_relaxation_at_depth(E,cap,nodes[a],depth,&alpha,&target);
        if(!isfinite(alpha) || alpha<0 || alpha>1 ||
           !pices_temperature_valid(E,target))
            pices_fail(E,"invalid depth-evaluated particle TA target/fraction");
        f=w[a]*alpha;
        *fraction+=f;*source+=f*target;
    }
    if(!isfinite(*fraction) || !isfinite(*source) ||
       *fraction<0 || *fraction>1+16*DBL_EPSILON)
        pices_fail(E,"invalid depth-evaluated particle TA reaction");
}

static double ta_particle_relax(const int *nodes,const double *w,
                                const double *alpha,const double *target,
                                double old)
{
    int a;double fraction=0,source=0;
    for(a=1;a<=8;a++) {
        double f=w[a]*alpha[nodes[a]];
        fraction+=f;source+=f*target[nodes[a]];
    }
    return (1.0-fraction)*old+source;
}

static void pices_assimilate(struct All_variables *E,double *g,double dt)
{
    int n,p,nodes[9],nn=E->lmesh.nno;double w[9],maximum=0,active=0;
    double *before=array(E,nn+1),*projected=array(E,nn+1);
    double *alpha=array(E,nn+1),*target=array(E,nn+1);
    double *particle_fraction=NULL,*particle_source=NULL;
    const int depth_profile=E->control.lith_age_asml_profile==1;
    const char *operator_name=depth_profile?"particle_relaxation_logistic_v1":"particle_relaxation_v1";
    double *save=E->T[1],time=E->monitor.elapsed_time,stored=0,reconciliation=0;
    memcpy(before,g,(nn+1)*sizeof(double));
    double before_rebase=energy(E,g);
    PT_CALL("ta_light",heat_quadrature(E,g,HEAT_REBASE,NULL));
    diagnostics.values[PD_REBASE]+=energy(E,g)-before_rebase;
    E->T[1]=g;E->monitor.elapsed_time=time+dt;
    lith_age_conform_tbc(E);
    lith_age_temperature_bound_adj(E,E->mesh.levmax);
    temperatures_conform_bcs(E);
    memset(E->assim_delta_T[1],0,(nn+1)*sizeof(double));
    if(depth_profile) {
        /* Evaluate the new profile at the particle radius, not at the radial
         * nodes. Each corner column retains its own trench-limited thickness;
         * the existing nonnegative wedge weights blend only its reaction.
         * Cache once: a thin supported layer can contain particles even when
         * neither radial grid node is eligible for nodal assimilation. */
        particle_fraction=array(E,E->trace.ntracers[1]+1);
        particle_source=array(E,E->trace.ntracers[1]+1);
        for(p=1;p<=E->trace.ntracers[1];p++) {
            double depth=E->sphere.ro-E->trace.basicq[1][2][p];
            if(depth<=0 || depth>=E->control.lith_age_depth)continue;
            tracer_temperature_weights(E,1,p,nodes,w);
            ta_particle_depth_reaction(E,1,nodes,w,depth,
                &particle_fraction[p],&particle_source[p]);
            active=fmax(active,particle_fraction[p]);
        }
    } else for(n=1;n<=nn;n++) {
        lith_age_relaxation_node(E,1,n,&alpha[n],&target[n]);
        if(!isfinite(alpha[n]) || alpha[n]<0 || alpha[n]>1 ||
           !pices_temperature_valid(E,target[n]))
            pices_fail(E,"invalid particle TA target/fraction");
        active=fmax(active,alpha[n]);
    }
    active=reduce(E,active,MPI_MAX);
    if(active>0) {
        /* Separate the pre-existing particle/grid reconciliation from TA.
         * TA storage below includes only the projection change caused by TA.
         * Use the configured absolute projection on both sides of TA. */
        project(E,E->trace.extraq[1][E->pices.slot],projected,1,g);
        for(n=1;n<=nn;n++)E->assim_delta_T[1][n]=projected[n]-before[n];
        reconciliation=energy(E,E->assim_delta_T[1]);
        for(p=1;p<=E->trace.ntracers[1];p++) {
            double old=E->trace.extraq[1][E->pices.slot][p],after;
            if(depth_profile)
                after=(1.0-particle_fraction[p])*old+particle_source[p];
            else {
                tracer_temperature_weights(E,1,p,nodes,w);
                after=ta_particle_relax(nodes,w,alpha,target,old);
            }
            if(!pices_temperature_valid(E,after)) {
                fprintf(stderr,"PICES_TA_INVALID rank=%d step=%d particle=%d before_nd=%.17g after_nd=%.17g after_K=%.17g operator=%s\n",
                    E->parallel.me,E->monitor.solution_cycles,p,old,after,E->data.Ttop+after*E->data.ref_temperature,operator_name);
                pices_fail(E,"invalid TA particle temperature");
            }
            E->trace.extraq[1][E->pices.slot][p]=after;
        }
        /* Use one identical projection boundary/initial state for both maps. */
        project(E,E->trace.extraq[1][E->pices.slot],g,1,E->T[1]);
        for(n=1;n<=nn;n++) {
            E->assim_delta_T[1][n]=g[n]-projected[n];
            maximum=fmax(maximum,fabs(E->assim_delta_T[1][n]));
            if(!pices_temperature_valid(E,g[n]))
                pices_fail(E,"invalid TA grid temperature");
        }
        stored=energy(E,E->assim_delta_T[1]);
    }
    fprintf(E->fp,"PICES_TA step=%d calls=1 time=%.17g dt=%.17g operator=%s stage=%s delta_max=%.17g storage=%.17g reconciliation_storage=%.17g total_grid_storage=%.17g\n",
        E->monitor.solution_cycles,(double)E->monitor.elapsed_time,dt,operator_name,
        E->pices.ta_before_heat?"before_heat":"after_heat",
        reduce(E,maximum,MPI_MAX),stored,reconciliation,stored+reconciliation);
    diagnostics.values[PD_TASTORE]=stored;
    diagnostics.values[PD_RECON]=reconciliation;
    PT_CALL("reservoir_audit",w85_res_ta(E,before,projected,g,active,particle_fraction));
    for(int e=1;e<=E->lmesh.nel;e++)for(int a=1;a<=8;a++)
        diagnostics.q[e*PD_NQ+PD_TA]+=E->pices.emass[e*8+a-1]*
            E->assim_delta_T[1][E->ien[1][e].node[a]];
    E->monitor.elapsed_time=time;E->T[1]=save;
    free(before);free(projected);free(alpha);free(target);
    free(particle_fraction);free(particle_source);
}

/* Opt-in sparse audit, at the post-advection composition stage. Sharing a
 * diagnostic node mask includes neighbors across MPI/cap seams without
 * modifying any physical field. Geometry is written once, compositions every
 * observed step, including the first occupied step after an empty episode. */
static void empty_audit(struct All_variables *E,const int *count)
{
    static FILE *out;
    static unsigned char *seen,*was_empty;
    static int last=-1;
    int e,a,d,step=E->monitor.solution_cycles;
    double *mask,active=0;
    if(!getenv("PICES_EMPTY_AUDIT") || step==last)return;
    if(!out) {
        char path[128];
        snprintf(path,sizeof(path),"PICES_Audit/rank_%06d.jsonl",E->parallel.me);
        out=fopen(path,"w");
        seen=calloc(E->lmesh.nel+1,1);was_empty=calloc(E->lmesh.nel+1,1);
        if(!out || !seen || !was_empty)pices_fail(E,"cannot initialize sparse empty audit");
        fprintf(out,"{\"type\":\"meta\",\"schema\":1,\"rank\":%d,\"stage\":\"post_advection_composition\",\"coordinates\":\"cartesian_radius_nd\",\"composition\":\"flavors_0_through_ncomp\",\"ri\":%.17g,\"ro\":%.17g,\"radius_km\":%.17g}\n",E->parallel.me,E->sphere.ri,E->sphere.ro,E->data.radius_km);
    }
    for(e=1;e<=E->lmesh.nel;e++)if(!count[e] || was_empty[e])active++;
    active=reduce(E,active,MPI_SUM);
    fprintf(out,"{\"type\":\"frame\",\"step\":%d,\"time_Ma\":%.17g}\n",step,(double)E->monitor.elapsed_time*E->data.scalet);
    if(active>0) {
        mask=calloc(E->lmesh.nno+1,sizeof(double));
        if(!mask)pices_fail(E,"sparse audit mask allocation failed");
        for(e=1;e<=E->lmesh.nel;e++)if(!count[e] || was_empty[e])
            for(a=1;a<=8;a++)mask[E->ien[1][e].node[a]]=1;
        exchange(E,mask);
        for(e=1;e<=E->lmesh.nel;e++) {
            int selected=0;double sum=0;
            for(a=1;a<=8;a++)if(mask[E->ien[1][e].node[a]]>0)selected=1;
            if(!selected)continue;
            if(!seen[e]) {
                fprintf(out,"{\"type\":\"mesh\",\"element\":%d,\"volume_nd\":%.17g,\"xyz\":[",e,E->eco[1][e].area);
                for(a=1;a<=8;a++)for(d=1;d<=3;d++)
                    fprintf(out,"%s%.17g",a==1 && d==1?"":",",E->x[1][d][E->ien[1][e].node[a]]);
                fprintf(out,"]}\n");seen[e]=1;
            }
            for(a=0;a<E->composition.ncomp;a++)sum+=E->composition.comp_el[1][a][e];
            fprintf(out,"{\"type\":\"cell\",\"step\":%d,\"element\":%d,\"count\":%d,\"c\":[%.17g",step,e,count[e],1-sum);
            for(a=0;a<E->composition.ncomp;a++)fprintf(out,",%.17g",E->composition.comp_el[1][a][e]);
            fprintf(out,"]}\n");
        }
        free(mask);
    }
    for(e=1;e<=E->lmesh.nel;e++)was_empty[e]=!count[e];
    if(fflush(out) || ferror(out))pices_fail(E,"sparse empty audit write failed");
    last=step;
}

/* Read-only coverage snapshots around movement. Never relocate, replenish,
 * or change composition while diagnosing an empty element. */
static int *coverage_before;
static int coverage_before_valid, coverage_before_particles;
static void capture_particle_coverage_timed_impl(struct All_variables *E)
{
    int p,e;
    if(!E->composition.on)return;
    if(!coverage_before)coverage_before=calloc(E->lmesh.nel+1,sizeof(int));
    if(!coverage_before)pices_fail(E,"coverage diagnostic allocation failed");
    memset(coverage_before,0,(E->lmesh.nel+1)*sizeof(int));
    for(p=1;p<=E->trace.ntracers[1];p++) {
        e=E->trace.ielement[1][p];
        if(e>0 && e<=E->lmesh.nel)coverage_before[e]++;
    }
    coverage_before_particles=E->trace.ntracers[1];coverage_before_valid=1;
}

static void capture_particle_coverage(struct All_variables *E)
{
 pt_push("capture_particle_coverage");
 capture_particle_coverage_timed_impl(E);
 pt_pop();
}


/* Counters describe this process lifetime, not checkpoint-persisted history. */
/* Optional global histogram and one-step transition census, not a sampler.
 * Restart seeds the previous counts from the restored state; no state edits. */
static void coverage_statistics(struct All_variables *E,const int *count)
{
    static int *previous,last=-1;
    int e,i,step=E->monitor.solution_cycles,valid;
    long long local[PICES_COVERAGE_STATS_SIZE]={0},global[PICES_COVERAGE_STATS_SIZE];
    if(!getenv("PICES_COVERAGE_STATS") || step==last)return;
    valid=previous && step==last+1;
    if(!previous)previous=calloc(E->lmesh.nel+1,sizeof(int));
    if(!previous)pices_fail(E,"coverage statistics allocation failed");
    for(e=1;e<=E->lmesh.nel;e++) {
        pices_coverage_count(local,count[e],previous[e],valid);
        previous[e]=count[e];
    }
    MPI_Allreduce(local,global,PICES_COVERAGE_STATS_SIZE,MPI_LONG_LONG_INT,MPI_SUM,E->parallel.world);
    if(E->parallel.me==0) {
        fprintf(E->fp,"PICES_COVERAGE_STATS step=%d stage=post_advection_composition transition_valid=%d bins=0,1,2,3,4,5,6,7,8,9plus histogram=",step,valid);
        for(i=0;i<10;i++)fprintf(E->fp,"%s%lld",i?",":"",global[i]);
        fprintf(E->fp," transitions=");
        for(i=0;i<100;i++)fprintf(E->fp,"%s%lld",i?",":"",global[10+i]);
        for(i=0;i<3;i++)fprintf(E->fp," low%d=%lld add%d=%lld",2<<i,global[110+2*i],2<<i,global[111+2*i]);
        fprintf(E->fp,"\n");
    }
    last=step;
}

static void report_empty_elements(struct All_variables *E)
{
    static int *streak,last_step=-1,peak;
    static long long fallback_total;
    int e,p,i,step=E->monitor.solution_cycles,longest=0;
    long long local[5]={0},global[5];
    double volume=0,domain=0,global_volume,global_domain,global_longest;
    int *direct=calloc(E->lmesh.nel+1,sizeof(int));
    if(!streak)streak=calloc(E->lmesh.nel+1,sizeof(int));
    if(!direct || !streak)pices_fail(E,"coverage monitor allocation failed");
    for(p=1;p<=E->trace.ntracers[1];p++) {
        e=E->trace.ielement[1][p];
        if(e<1 || e>E->lmesh.nel)local[2]++;else direct[e]++;
    }
    for(e=1;e<=E->lmesh.nel;e++) {
        int count=0;double v=E->eco[1][e].area;
        for(i=0;i<E->trace.nflavors;i++)count+=E->trace.ntracer_flavor[1][i][e];
        if(count!=direct[e])local[3]++;
        if(!isfinite(v) || v<=0)pices_fail(E,"invalid coverage element volume");
        domain+=v;
        if(!direct[e]) {local[4]++;volume+=v;}
        if(step!=last_step) {
            if(!direct[e]) {
                if(streak[e]==0) {
                    double x=0,y=0,z=0,rad=0;
                    for(int a=1;a<=8;a++){int n=E->ien[1][e].node[a];x+=E->x[1][1][n];y+=E->x[1][2][n];z+=E->x[1][3][n];rad+=E->sx[1][3][n];}
                    fprintf(E->trace.fpt,"PICES_EMPTY_EVENT step=%d element=%d event=begin lon_deg=%.17g lat_deg=%.17g depth_km=%.17g\n",step,e,atan2(y,x)*180/M_PI,atan2(z,hypot(x,y))*180/M_PI,(E->sphere.ro-rad/8)*E->data.radius_km);
                }
                streak[e]++;
            } else if(streak[e]) {
                fprintf(E->trace.fpt,"PICES_EMPTY_EVENT step=%d element=%d event=recovered empty_steps=%d count=%d\n",step,e,streak[e],direct[e]);streak[e]=0;
            }
        }
        if(streak[e]>longest)longest=streak[e];
    }
    local[0]=coverage_before_valid?coverage_before_particles:E->trace.ntracers[1];
    local[1]=E->trace.ntracers[1];
    MPI_Allreduce(local,global,5,MPI_LONG_LONG_INT,MPI_SUM,E->parallel.world);
    if(global[0]!=global[1] || global[2] || global[3]) {
        if(local[2] || local[3] || E->parallel.me==0) {
            fprintf(stderr,"PICES_BALANCE_FAILURE rank=%d step=%d before=%lld after=%lld invalid_hosts=%lld count_mismatch_elements=%lld local_invalid=%lld local_mismatch=%lld\n",
                    E->parallel.me,step,global[0],global[1],global[2],global[3],local[2],local[3]);
            fflush(stderr);
        }
        pices_fail(E,"particle conservation/host/count failure");
    }
    global_volume=reduce(E,volume,MPI_SUM);global_domain=reduce(E,domain,MPI_SUM);
    global_longest=reduce(E,longest,MPI_MAX);if(global_longest>peak)peak=(int)global_longest;
    if(step!=last_step)fallback_total+=global[4];
    if(E->parallel.me==0) {
        fprintf(E->fp,"PICES_PARTICLE_BALANCE step=%d before_valid=%d before=%lld after=%lld delta=%lld invalid_hosts=%lld count_mismatch_elements=%lld empty_elements=%lld\n",step,coverage_before_valid,global[0],global[1],global[1]-global[0],global[2],global[3],global[4]);
        fprintf(E->fp,"PICES_EMPTY_MONITOR step=%d empty=%lld volume_nd=%.17g volume_fraction=%.17g longest_current=%d longest_since_start=%d fallback_element_steps=%lld policy=%s\n",step,global[4],global_volume,global_volume/global_domain,(int)global_longest,peak,fallback_total,E->pices.volume_mode==2?"conservative_capacity_reconstruction":"retain_previous_composition");
        fflush(E->fp);
    }
    if(pices_motion_enabled(E) && E->parallel.me==161 && E->lmesh.nel>=27151)
        fprintf(E->trace.fpt,"PICES_EMPTY_TARGET step=%d element=27151 count=%d streak=%d\n",step,direct[27151],streak[27151]);
    if(getenv("PICES_COVERAGE_PROBE")) {
        extern void pices_coverage_probe(struct All_variables *,int *,int,int);
        pices_coverage_probe(E,direct,coverage_before_valid,global[4]>0);
    }
    coverage_statistics(E,direct);
    empty_audit(E,direct);
    fflush(E->trace.fpt);last_step=step;free(direct);coverage_before_valid=0;
}

static void composition_check(struct All_variables *E)
{
    int e,i,p,total,counts[2]={0,0},global[2];
    const int ulvz=E->viscosity.ulvz_thickness_km>0;
    double error=0,global_error,cmin=1,cmax=0,global_min,global_max;
    if(!E->composition.on)return;
    report_empty_elements(E);
    for(p=1;p<=E->trace.ntracers[1];p++) {
        double flavor=E->trace.extraq[1][0][p];
        if(flavor==E->control.kC_primordial_flavor)counts[0]++;
        if(ulvz && flavor==21)counts[1]++;
    }
    for(e=1;e<=E->lmesh.nel;e++) {
        total=0;
        for(i=0;i<E->trace.nflavors;i++)total+=E->trace.ntracer_flavor[1][i][e];
        /* Ratio method retains the last valid composition when empty. */
        for(i=0;i<E->composition.ncomp;i++) {
            double c=E->composition.comp_el[1][i][e];
            if(!isfinite(c) || c<0 || c>1)pices_fail(E,"invalid composition fraction");
            if(total>0 && E->pices.volume_mode!=2)error=fmax(error,fabs(c-E->trace.ntracer_flavor[1][i+1][e]/(double)total));
        }
        if(E->control.kC_primordial_flavor>0 && E->control.kC_primordial_flavor<=E->composition.ncomp) {
            double c=E->composition.comp_el[1][E->control.kC_primordial_flavor-1][e];
            cmin=fmin(cmin,c);cmax=fmax(cmax,c);
        }
    }
    MPI_Allreduce(counts,global,ulvz?2:1,MPI_INT,MPI_SUM,E->parallel.world);
    global_error=reduce(E,error,MPI_MAX);
    global_min=reduce(E,cmin,MPI_MIN);global_max=reduce(E,cmax,MPI_MAX);
    if(global_error>1e-12)pices_fail(E,"composition/count mismatch");
    pices_composition_volume_check(E);
    fprintf(E->fp,"PICES_COMPOSITION step=%d primordial=%d error=%.17g Cmin=%.17g Cmax=%.17g kC_ratio=%.17g\n",
        E->monitor.solution_cycles,global[0],global_error,global_min,global_max,E->control.kC_ratio);
    if(ulvz && E->parallel.me==0)
        fprintf(E->fp,"PICES_ULVZ_COUNT step=%d C21_particles=%d C24_particles=%d\n",
                E->monitor.solution_cycles,global[1],global[0]);
}

/* Same executable/decomposition only: hash initialized physical arrays, not
 * velocity/pressure (which legitimately differ between tolerance policies).
 * One small ordered rank digest is gathered; no particle snapshot is written. */
static void stokes_initial_identity(struct All_variables *E)
{
    PicesSHA grid,particles,combined;
    char local[130],grid_hex[65],particle_hex[65],*all=NULL;
    int m,d,n;
    unsigned long long count=0,total=0;
    if(!E->control.pices_stokes_diagnostics)return;
    pices_sha_init(&grid);pices_sha_init(&particles);
    for(m=1;m<=E->sphere.caps_per_proc;m++) {
        n=E->trace.ntracers[m];count+=(unsigned long long)n;
        pices_sha_add(&particles,&n,sizeof(n));
        for(d=0;d<6;d++)
            pices_sha_add(&particles,E->trace.basicq[m][d]+1,n*sizeof(double));
        if(E->trace.nflavors)
            pices_sha_add(&particles,E->trace.extraq[m][0]+1,n*sizeof(double));
        pices_sha_add(&particles,E->trace.extraq[m][E->pices.slot]+1,n*sizeof(double));
        n=E->lmesh.nno;
        pices_sha_add(&grid,&n,sizeof(n));
        pices_sha_add(&grid,E->T[m]+1,n*sizeof(E->T[m][0]));
        if(E->composition.on)for(d=0;d<E->composition.ncomp;d++)
            pices_sha_add(&grid,E->composition.comp_node[m][d]+1,n*sizeof(double));
    }
    pices_sha_end(&grid,local);pices_sha_end(&particles,local+65);
    if(E->parallel.me==0) {
        all=malloc((size_t)E->parallel.nproc*130);
        if(!all)pices_fail(E,"cannot allocate initial Stokes identity digests");
    }
    MPI_Gather(local,130,MPI_CHAR,all,130,MPI_CHAR,0,E->parallel.world);
    MPI_Reduce(&count,&total,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,E->parallel.world);
    if(E->parallel.me==0) {
        pices_sha_init(&combined);
        for(m=0;m<E->parallel.nproc;m++)pices_sha_add(&combined,all+130*m,64);
        pices_sha_end(&combined,grid_hex);
        pices_sha_init(&combined);
        for(m=0;m<E->parallel.nproc;m++)pices_sha_add(&combined,all+130*m+65,64);
        pices_sha_end(&combined,particle_hex);
        fprintf(E->fp,"PICES_STOKES_INIT step=%d ranks=%d particles=%llu grid_sha256=%s particles_sha256=%s ordering=rank_cap_array_v1\n",
                E->monitor.solution_cycles,E->parallel.nproc,total,grid_hex,particle_hex);
        fflush(E->fp);free(all);
    }
}

void pices_initialize(struct All_variables *E)
{
    int p,n,a,nodes[9]; double w[9],v;
    if(E->pices.initialized) pices_fail(E,"duplicate PICES initialization");
    pices_validate(E);
    if(E->pices.slot<0) pices_fail(E,"Tp slot was not registered before tracer allocation");
    for(p=1;p<=E->trace.ntracers[1];p++) {
        tracer_temperature_weights(E,1,p,nodes,w);v=0;
        for(a=1;a<=8;a++) v+=w[a]*E->T[1][nodes[a]];
        E->trace.extraq[1][E->pices.slot][p]=v;
    }
    for(n=1;n<=E->lmesh.nno;n++) E->Tdot[1][n]=0;
    pices_motion_initialize(E);
    p5_particle_initial(E);
    pices_composition_volume_initialize(E,0);
    if(!pices_volume_control_enabled(E))pices_composition_volume_reconstruct(E);
    composition_check(E);
    assemble(E,E->T[1]); E->pices.initialized=1;
    stokes_initial_identity(E);
    if(!pices_volume_control_enabled(E))pices_volume_audit_initialize(E);
    fprintf(E->fp,"PICES_INIT method=P1_v1 Tp_slot=%d ntracers=%d kappa=%.17g dt_heat=%.17g min_edge=%.17g no_diffusion=%d checkpoint=%d eba=%d\n",E->pices.slot,E->trace.ntracers[1],E->pices.kappa,E->pices.dt_heat,E->pices.min_edge,E->pices.no_diffusion,E->pices.checkpoint,E->pices.eba);
    fflush(E->fp);
    /* Explicit transport-only experiment, shared by standalone and Pyre.
     * Finish collectively before either driver advances heat or Stokes. */
    if(pices_volume_control_enabled(E)) {
        pices_volume_control_run(E);
        MPI_Finalize();
        exit(EXIT_SUCCESS);
    }
}

/* Bound the outer step; heat/source subcycling has its own stability limit.
 * Existing clocks are float: use an explicit resolution bound at forcing knots. */
int pices_time_finished(struct All_variables *E)
{
    double age=E->control.start_age-(double)E->monitor.elapsed_time*E->data.scalet;
    return E->pices.enabled && E->advection.fixed_timestep==0 &&
        (E->control.lith_age || E->control.vbcs_file) &&
        age<=4*FLT_EPSILON*fmax(1.0,fabs(E->control.start_age));
}

/* Use the same element-local estimate for automatic and fixed steps, including
 * empty elements. The default is max nodal speed / shortest physical edge.
 * Directional mode pairs the unmodified spherical components with the same
 * physical lengths as std_timestep. Sum at each node before maximizing so
 * opposing velocities cannot cancel. Neither metric is a trajectory bound.
 */
static double particle_cfl_rate(struct All_variables *E,double *legacy_rate,double *edge_rate)
{
    int e,a,d,n,directional=E->pices.directional_cfl;
    double crossing=DBL_MAX,speed=0,peak=0;
    if(!E->pices.cfl_edge)pices_fail(E,"particle CFL before geometry assembly");
    for(e=1;e<=E->lmesh.nel;e++) {
        double u=0,h=E->pices.cfl_edge[e],inv[4];
        if(!(h>0) || !isfinite(h))pices_fail(E,"invalid particle CFL element length");
        if(directional)for(d=1;d<=3;d++) {
            double length=E->eco[1][e].size[d];
            if(!(length>0) || !isfinite(length))pices_fail(E,"invalid directional CFL element length");
            inv[d]=1.0/length;
        }
        for(a=1;a<=8;a++) {
            double v=0,rate=0;
            n=E->ien[1][e].node[a];
            for(d=1;d<=3;d++) {
                /* Preserve the original scalar metric's product precision. */
                v+=E->sphere.cap[1].V[d][n]*E->sphere.cap[1].V[d][n];
                if(directional)rate+=fabs(E->sphere.cap[1].V[d][n])*inv[d];
            }
            if(!isfinite(v))pices_fail(E,"nonfinite particle CFL velocity");
            if(directional) {
                if(!isfinite(rate))pices_fail(E,"nonfinite directional CFL rate");
                peak=fmax(peak,rate);
            }
            u=fmax(u,sqrt(v));
        }
        speed=fmax(speed,u);
        if(u>0)crossing=fmin(crossing,h/u);
    }
    crossing=reduce(E,crossing,MPI_MIN);
    speed=reduce(E,speed,MPI_MAX);
    *legacy_rate=speed/E->pices.min_edge;
    if(!(crossing>0) || !isfinite(1/crossing))pices_fail(E,"invalid particle CFL crossing time");
    *edge_rate=crossing==DBL_MAX?0:1/crossing;
    return directional?reduce(E,peak,MPI_MAX):*edge_rate;
}

static const char *particle_cfl_metric(struct All_variables *E)
{
    return E->pices.directional_cfl?"element_directional_max_nodal_l1":"element_min_edge_max_nodal_speed";
}

static double checked_particle_cfl(struct All_variables *E,double dt,double *legacy_cfl)
{
    double legacy,edge,rate=particle_cfl_rate(E,&legacy,&edge),cfl=dt*rate;
    *legacy_cfl=dt*legacy;
    if(!(dt>0) || !isfinite(cfl) || cfl>E->pices.cfl*(1+8*FLT_EPSILON))
        pices_fail(E,"timestep exceeds element-local pices_cfl; reduce fixed_timestep");
    return cfl;
}

void pices_limit_timestep(struct All_variables *E)
{
    double limit=E->advection.timestep,candidate=limit,particle,age=-1,knot=0;
    double rate,legacy_rate,edge_rate;
    if(!E->pices.initialized || !(E->data.scalet>0))pices_fail(E,"automatic step before PICES setup");
    rate=particle_cfl_rate(E,&legacy_rate,&edge_rate);
    particle=rate>0?E->pices.cfl/rate:DBL_MAX;
    limit=fmin(limit,fmin(particle,E->pices.max_timestep_Ma/E->data.scalet));
    if(E->control.lith_age || E->control.vbcs_file) {
        double resolution=4*FLT_EPSILON*fmax(1.0,fabs(E->control.start_age));
        age=E->control.start_age-(double)E->monitor.elapsed_time*E->data.scalet;
        if(pices_time_finished(E))pices_fail(E,"automatic step requested past present day; stop the time controller");
        knot=age-floor(age);
        if(knot<=resolution)knot=fmin(age,1.0);
        limit=fmin(limit,fmin(age,knot)/E->data.scalet);
    }
    if(!(limit>0) || !isfinite(limit))pices_fail(E,"invalid automatic timestep");
    E->advection.timestep=(float)limit;
    if(E->advection.timestep>limit)E->advection.timestep=nextafterf(E->advection.timestep,0.f);
    if(E->monitor.elapsed_time+E->advection.timestep==E->monitor.elapsed_time)
        pices_fail(E,"automatic timestep below clock resolution");
    fprintf(E->fp,"PICES_TIMESTEP step=%d candidate=%.17g dt=%.17g particle_limit=%.17g age_Ma=%.17g knot_Ma=%.17g cfl_target=%.17g cfl_metric=%s legacy_particle_limit=%.17g edge_particle_limit=%.17g\n",
        E->monitor.solution_cycles,candidate,(double)E->advection.timestep,particle,age,knot,E->pices.cfl,particle_cfl_metric(E),
        legacy_rate>0?E->pices.cfl/legacy_rate:DBL_MAX,edge_rate>0?E->pices.cfl/edge_rate:DBL_MAX);
}

/* Read-only operator-stage minima. Locations use the owning rank and local
 * index; no persistent particle ID is implied. K units match profile output. */
static void stage_minima_timed_impl(struct All_variables *E,const double *g,const char *stage,int substep)
{
    struct {double value;int rank;} local,global;
    int kind,i,index=0,nn=E->lmesh.nno;
    double loc[4];
    if(!E->pices.ta_before_heat)return;
    for(kind=0;kind<2;kind++) {
        local.value=DBL_MAX;local.rank=E->parallel.me;
        for(i=1;i<=(kind?E->trace.ntracers[1]:nn);i++) {
            double v=kind?E->trace.extraq[1][E->pices.slot][i]:g[i];
            if(v<local.value){local.value=v;index=i;}
        }
        MPI_Allreduce(&local,&global,1,MPI_DOUBLE_INT,MPI_MINLOC,E->parallel.world);
        if(E->parallel.me==global.rank) {
            loc[0]=index;
            for(i=0;i<3;i++)loc[i+1]=kind?E->trace.basicq[1][i][index]:E->sx[1][i+1][index];
        }
        MPI_Bcast(loc,4,MPI_DOUBLE,global.rank,E->parallel.world);
        if(E->parallel.me==0)fprintf(E->fp,
            "PICES_STAGE step=%d stage=%s substep=%d field=%s Tmin_K=%.17g rank=%d index=%.0f lon_deg=%.17g lat_deg=%.17g depth_km=%.17g\n",
            E->monitor.solution_cycles,stage,substep,kind?"particle":"grid",
            E->data.Ttop+E->data.ref_temperature*global.value,global.rank,loc[0],
            loc[2]*180/M_PI,90-loc[1]*180/M_PI,(E->sphere.ro-loc[3])*E->data.radius_km);
    }
}

static void stage_minima(struct All_variables *E,const double *g,const char *stage,int substep)
{
 pt_push("stage_minima");
 stage_minima_timed_impl(E,g,stage,substep);
 pt_pop();
}


void pices_advance(struct All_variables *E)
{
    int n,e,a,b,p,s,ns,nodes[9];
    int nn=E->lmesh.nno,np;
    double dt=E->advection.timestep,cfl,legacy_cfl,ds,w[9],remaining;
    double *g,*old,*dg,*sub,*mapped,*rhs,*previous;
    double ledger[7]={0,0,0,0,0,0,0};
    double before,advected,heated,mismatch=0,submax=0,tmin=DBL_MAX,tmax=-DBL_MAX;
    FILE *f;
    if(!E->pices.initialized) pices_fail(E,"PICES not initialized");
    pt_begin(E);
    w85_sample_begin(E);
    f=fopen("rheo.dat","r"); if(f) { fclose(f); pices_fail(E,"rheo.dat temperature edits unsupported"); }
    if(!(dt>0) || !isfinite(dt)) pices_fail(E,"invalid timestep");
    cfl=checked_particle_cfl(E,dt,&legacy_cfl);
    if(!E->pices.eba && dt/E->pices.dt_heat>E->pices.max_substeps) pices_fail(E,"heat substep limit exceeded before particle movement");
    ns=E->pices.eba?1:(int)ceil(dt/E->pices.dt_heat);if(ns<1) ns=1;
    g=array(E,nn+1);old=array(E,nn+1);dg=array(E,nn+1);mapped=array(E,nn+1);rhs=array(E,nn+1);previous=array(E,nn+1);
    for(n=1;n<=nn;n++) previous[n]=E->T[1][n];
    PT_CALL("reservoir_audit",w85_res_begin(E,previous));
    if(E->pices.eba)PT_CALL("step_start_light",heat_quadrature(E,previous,HEAT_REBASE,NULL));
    before=energy(E,previous);
    PT_CALL("reservoir_audit",w85_res_before(E,previous));
    diagnostics.valid=0;diagnostics.step=E->monitor.solution_cycles;
    memset(diagnostics.values,0,sizeof(diagnostics.values));
    if(!diagnostics.q) {
        diagnostics.q=array(E,(E->lmesh.nel+1)*PD_NQ);
        diagnostics.trial=array(E,(E->lmesh.nel+1)*PD_NQ);
        diagnostics.volume=array(E,E->lmesh.nel+1);
    }
    memset(diagnostics.q,0,(E->lmesh.nel+1)*PD_NQ*sizeof(double));

    PT_CALL("phase_audit",w85_phase_begin(E));
    PT_CALL("volume_audit",pices_volume_audit_begin(E));
    PT_CALL("composition_volume",pices_composition_volume_begin(E));
    capture_particle_coverage(E);
    PT_CALL("tracer_move",tracer_move_particles(E));
    PT_CALL("volume_audit",pices_volume_audit_moved(E));
    /* Reclassify once at the arrival age, before conductivity is evaluated.
     * Like TA, this temporary clock view does not commit the accepted step. */
    {
        double time=E->monitor.elapsed_time;
        E->monitor.elapsed_time=time+dt;
        if(E->trace.reclassify_flavors) {PT_CALL("lith_age_reclassify",lith_age_conform_tbc(E));}
        PT_CALL("composition_update",tracer_update_composition(E));
        PT_CALL("volume_audit",pices_volume_audit_rebuilt(E));
        composition_check(E);
        E->monitor.elapsed_time=time;
    }
    np=E->trace.ntracers[1];sub=array(E,np+1);
    temperatures_conform_bcs(E);
    project(E,E->trace.extraq[1][E->pices.slot],g,1,E->T[1]);
    advected=energy(E,g);remaining=dt;
    PT_CALL("reservoir_audit",w85_res_remap(E,g));
    stage_minima(E,g,"after_remap",-1);
    if(E->pices.p4 && E->pices.ta_before_heat && E->control.lith_age) {
        PT_CALL("temperature_assimilation",pices_assimilate(E,g,dt));
        stage_minima(E,g,"after_ta_before_heat",-1);
    }
    if(E->pices.p4) {E->pices.cbf_valid=0;memset(E->pices.heat_residual,0,(E->lmesh.nel+1)*8*sizeof(double));}
    for(s=0;E->pices.eba ? remaining>0 : s<ns;s++) {
        if(s>=E->pices.max_substeps)pices_fail(E,"heat substep limit exceeded");
        memcpy(old,g,(nn+1)*sizeof(double));memset(rhs,0,(nn+1)*sizeof(double));
        if(E->pices.eba) {ds=eba_heat_stage(E,g,old,rhs,remaining,ledger);remaining-=ds;}
        else {
        ds=(s==ns-1)?remaining:dt/ns;remaining-=ds;
        for(e=1;e<=E->lmesh.nel;e++) for(a=1;a<=8;a++) for(b=1;b<=8;b++)
            rhs[E->ien[1][e].node[a]]-=E->pices.K[e*64+(a-1)*8+b-1]*old[E->ien[1][e].node[b]];
        exchange(E,rhs);
        for(n=1;n<=nn;n++) {
            if(!fixed(E,n)) g[n]=old[n]+ds*rhs[n]/E->pices.mass[n];
            dg[n]=g[n]-old[n];
            if(!pices_temperature_valid(E,g[n])) pices_fail(E,"invalid grid temperature");
        }
        }
        PT_CALL("phase_audit",w85_phase_accept(E,old,g,ds));
        stage_minima(E,g,"heat_before_particle",s);
        pt_push("particle_heat_update");
        for(n=1;n<=nn;n++)dg[n]=g[n]-old[n];
        for(p=1;p<=np;p++) {
            double factor,tau,kappa;
            tracer_temperature_weights(E,1,p,nodes,w);e=E->trace.ielement[1][p];
            kappa=E->pices.eba?E->pices.ekappa[e]:E->pices.kappa;
            tau=kappa>0 ? E->pices.length[e]*E->pices.length[e]/kappa : DBL_MAX;
            factor=kappa>0 ? -expm1(-ds/tau):0;
            sub[p]=(interp(nodes,w,g)-E->trace.extraq[1][E->pices.slot][p])*factor;
            if(fabs(sub[p])>submax)submax=fabs(sub[p]);
        }
        project(E,sub,mapped,0,NULL);
        /* Prescribed temperatures have no grid increment. Returning the
         * projected subgrid correction there would drive boundary particles
         * past the imposed temperature even when the grid stays fixed. */
        if(E->pices.eba)
            for(n=1;n<=nn;n++) if(fixed(E,n)) mapped[n]=0.;
        for(n=1;n<=nn;n++) mapped[n]=dg[n]-mapped[n];
        for(p=1;p<=np;p++) {
            double *tp=&E->trace.extraq[1][E->pices.slot][p];
            tracer_temperature_weights(E,1,p,nodes,w);
            *tp+=sub[p]+interp(nodes,w,mapped);
            if(!pices_temperature_valid(E,*tp)) pices_fail(E,"invalid particle temperature");
        }
        pt_pop();
        stage_minima(E,g,"after_particle_heat",s);
    }
    pt_push("thermal_finish_diagnostics");
    if(E->control.RH!=1 && E->control.record_every>0 && E->monitor.solution_cycles%E->control.record_every==0)composition_heating_report(E);
    if(E->pices.eba) {
        ns=s;for(a=0;a<7;a++)ledger[a]=reduce(E,ledger[a],MPI_SUM);
        PT_CALL("phase_audit",w85_phase_finish(E,ledger));
        fprintf(E->fp,"PICES_EBA step=%d storage=%.17g internal=%.17g adiabatic=%.17g viscous=%.17g phase_pressure=%.17g boundary_reaction=%.17g\n",E->monitor.solution_cycles,ledger[0],ledger[1],ledger[2],ledger[3],ledger[4],ledger[5]);
    }
    if(E->pices.eba)fprintf(E->fp,"PICES_VISCOUS step=%d mode=%d raw=%.17g applied=%.17g state=accepted_stokes\n",
        E->monitor.solution_cycles,E->control.qvis_mode,ledger[6],ledger[3]);
    heated=E->pices.eba?advected+ledger[0]:energy(E,g);
    if(E->pices.p4) {
        E->pices.cbf_valid=1;
        if(E->control.lith_age && !E->pices.ta_before_heat)pices_assimilate(E,g,dt);
    }
    project(E,E->trace.extraq[1][E->pices.slot],mapped,0,g);
    for(n=1;n<=nn;n++) {
        double error=fabs(mapped[n]-g[n]);
        if(!fixed(E,n) && error>mismatch)mismatch=error;
        E->T[1][n]=g[n]; E->Tdot[1][n]=0; /* legacy Eulerian derivative intentionally unavailable */
        if(g[n]<tmin)tmin=g[n];if(g[n]>tmax)tmax=g[n];
    }
    E->monitor.T_interior=reduce(E,tmax,MPI_MAX);
    E->advection.timesteps++;E->advection.total_timesteps++;
    E->advection.last_sub_iterations=ns;E->monitor.elapsed_time+=dt;
    audit_temperature(E,"thermal_exit",ns,-1);
    if(E->pices.eba) {
        double *v=diagnostics.values,lo=DBL_MAX,hi=-DBL_MAX,sum=0;
        const double length=E->data.radius_km*1000.0;
        v[PD_DT]=dt;v[PD_TIME]=E->monitor.elapsed_time;
        v[PD_BEFORE]=before;v[PD_AFTER]=energy(E,g);v[PD_REMAP]=advected-before;
        v[PD_HEAT]=ledger[0];v[PD_BOUNDARY]=ledger[5];
        v[PD_QINTERNAL]=ledger[1];v[PD_QADI]=-ledger[2];v[PD_QVISC]=ledger[3];
        v[PD_QPHASE]=-ledger[4];v[PD_QRAW]=ledger[6];
        v[PD_HEAT_RESIDUAL]=ledger[0]-ledger[1]-ledger[2]-ledger[3]-ledger[4]-ledger[5];
        v[PD_RESIDUAL]=v[PD_AFTER]-before-v[PD_REMAP]-v[PD_REBASE]
            -ledger[1]-ledger[2]-ledger[3]-ledger[4]-ledger[5]-v[PD_TASTORE]-v[PD_RECON];
        for(p=1;p<=np;p++) {
            double t=E->data.Ttop+E->data.ref_temperature*E->trace.extraq[1][E->pices.slot][p];
            lo=fmin(lo,t);hi=fmax(hi,t);sum+=t;
        }
        v[PD_PARTICLES]=reduce(E,(double)np,MPI_SUM);
        v[PD_TPMIN]=reduce(E,lo,MPI_MIN);v[PD_TPMAX]=reduce(E,hi,MPI_MAX);
        v[PD_TPMEAN]=reduce(E,sum,MPI_SUM)/v[PD_PARTICLES];
        v[PD_GRIDMIN]=E->data.Ttop+E->data.ref_temperature*reduce(E,tmin,MPI_MIN);
        v[PD_GRIDMAX]=E->data.Ttop+E->data.ref_temperature*reduce(E,tmax,MPI_MAX);
        v[PD_ENERGY_SCALE]=E->data.k0*E->data.ref_temperature*length*E->data.scalet*1e6*365.25*86400;
        v[PD_POWER_DENSITY_SCALE]=E->data.k0*E->data.ref_temperature/(length*length);
        PT_CALL("reservoir_audit",w85_res_finish(E,g,v));
        for(e=1;e<=E->lmesh.nel;e++)for(a=0;a<PD_NQ;a++)
            diagnostics.q[e*PD_NQ+a]/=dt*diagnostics.volume[e];
        diagnostics.valid=1;
        if(E->parallel.me==0) {
            fprintf(E->fp,"PICES_DIAGNOSTICS step=%d stage=accepted_step scope=global energy=frozen_capacity_T source=accepted_step_average",diagnostics.step);
            for(a=0;a<PD_NVALUES;a++)fprintf(E->fp," %s=%.17g",pices_diagnostic_names[a],v[a]);
            fprintf(E->fp,"\n");
        }
    }

    fprintf(E->fp,"PICES_STEP step=%d rank=%d time=%.17g dt=%.17g substeps=%d particles=%d cfl=%.17g Tmin=%.17g Tmax=%.17g mismatch=%.17g subgrid_max=%.17g remap_energy=%.17g heat_energy=%.17g derivative=heat_stage_only cfl_legacy=%.17g cfl_target=%.17g cfl_metric=%s\n",E->monitor.solution_cycles,E->parallel.me,(double)E->monitor.elapsed_time,dt,ns,np,cfl,reduce(E,tmin,MPI_MIN),reduce(E,tmax,MPI_MAX),reduce(E,mismatch,MPI_MAX),reduce(E,submax,MPI_MAX),advected-before,heated-advected,legacy_cfl,E->pices.cfl,particle_cfl_metric(E));
    fflush(E->fp);
    free(g);free(old);free(dg);free(mapped);free(rhs);free(previous);free(sub);
    pt_pop();w85_sample_end(E);pt_end(E,ns);
}

/* The same-partition checkpoint stores the accepted element.  The flavor
 * counts were just rebuilt from it.  A new search on a shared face can find
 * a different, equally valid element and invalidate those counts.  Reject a
 * bad saved host rather than relocating particles during restart. */
static void pices_restore_particles(struct All_variables *E)
{
    enum { TOTAL, INVALID, PROBED, CHANGED, UNRESOLVED, MISMATCH, NSTATS };
    long long local[NSTATS]={0},global[NSTATS];
    int p,e;
    const int audit=pt_on() && getenv("PICES_W85_PHASE_INTERVAL")!=NULL;
    int *delta=audit?calloc(E->lmesh.nel+1,sizeof(int)):NULL;
    int checked=E->trace.istat_elements_checked,full=E->trace.istat1;
    if(audit && !delta)pices_fail(E,"restart host audit allocation failed");
    local[TOTAL]=E->trace.ntracers[1];
    for(p=1;p<=E->trace.ntracers[1];p++) {
        double tp=E->trace.extraq[1][E->pices.slot][p];
        double **q=E->trace.basicq[1];
        int saved=E->trace.ielement[1][p];
        if(!pices_temperature_valid(E,tp)) pices_fail(E,"invalid restored Tp");
        if(!pices_motion_host_valid(E,1,p)) {
            if(++local[INVALID]<=2)
                fprintf(stderr,"PICES_RESTART_INVALID rank=%d step=%d particle=%d saved=%d spherical=%.17g,%.17g,%.17g xyz=%.17g,%.17g,%.17g\n",
                        E->parallel.me,E->monitor.solution_cycles,p,saved,
                        q[0][p],q[1][p],q[2][p],q[3][p],q[4][p],q[5][p]);
            continue;
        }
        /* W85 only: replay the legacy search without assigning its result.
         * The radial locator has an open top and aborts on equality. */
        if(audit) {
            int blind;
            if(q[2][p]>=E->sx[1][3][E->lmesh.noz]) {
                local[UNRESOLVED]++;
                continue;
            }
            blind=E->trace.iget_element(E,1,p,-99,q[3][p],q[4][p],q[5][p],
                                        q[0][p],q[1][p],q[2][p]);
            if(blind<1 || blind>E->lmesh.nel) {local[UNRESOLVED]++;continue;}
            local[PROBED]++;
            if(blind!=saved) {
                delta[saved]--;delta[blind]++;
                if(++local[CHANGED]<=2)
                    fprintf(stderr,"PICES_RESTART_TIE rank=%d step=%d particle=%d saved=%d blind=%d spherical=%.17g,%.17g,%.17g\n",
                            E->parallel.me,E->monitor.solution_cycles,p,saved,blind,q[0][p],q[1][p],q[2][p]);
            }
        }
    }
    if(audit) {
        E->trace.istat_elements_checked=checked;
        E->trace.istat1=full;
        for(e=1;e<=E->lmesh.nel;e++)if(delta[e])local[MISMATCH]++;
        free(delta);
    }
    if(local[INVALID] || local[CHANGED])fflush(stderr);
    MPI_Allreduce(local,global,NSTATS,MPI_LONG_LONG_INT,MPI_SUM,E->parallel.world);
    if(E->parallel.me==0) {
        fprintf(E->fp,"PICES_RESTART_HOSTS step=%d particles=%lld invalid_saved=%lld blind_probed=%lld blind_changed=%lld blind_unresolved=%lld blind_count_mismatch_elements=%lld\n",
                E->monitor.solution_cycles,global[TOTAL],global[INVALID],global[PROBED],
                global[CHANGED],global[UNRESOLVED],global[MISMATCH]);
        fflush(E->fp);
    }
    if(global[INVALID])pices_fail(E,"invalid restored particle host or interpolation weights");
}

void pices_restore(struct All_variables *E)
{
    int n;
    pices_validate(E);
    if(E->pices.initialized || E->pices.slot<0) pices_fail(E,"invalid restore lifecycle");
    pices_restore_particles(E);
    for(n=1;n<=E->lmesh.nno;n++)
        if(!pices_temperature_valid(E,E->T[1][n])) pices_fail(E,"invalid restored T");
    if(E->pices.p4 && E->control.lith_age) {
        lith_age_conform_tbc(E);
        lith_age_temperature_bound_adj(E,E->mesh.levmax);
        temperatures_conform_bcs(E);
    }
    pices_composition_volume_initialize(E,1);
    pices_composition_volume_reconstruct(E);
    composition_check(E);
    assemble(E,E->T[1]); E->pices.initialized=1;
    E->advection.total_timesteps=E->monitor.solution_cycles+1;
    E->monitor.T_interior=0;
    for(n=1;n<=E->lmesh.nno;n++) if(E->T[1][n]>E->monitor.T_interior) E->monitor.T_interior=E->T[1][n];
    E->monitor.T_interior=reduce(E,E->monitor.T_interior,MPI_MAX);
    fprintf(E->fp,"PICES_RESTORE step=%d particles=%d Tp_slot=%d time=%.17g\n",E->monitor.solution_cycles,E->trace.ntracers[1],E->pices.slot,(double)E->monitor.elapsed_time);
    /* The restored checkpoint is already a completed state; it is a new
     * diagnostic baseline, never a reconstruction of the original step zero. */
    pices_volume_audit_initialize(E);
    pices_volume_audit_commit(E);
    pices_composition_volume_commit(E);
}
