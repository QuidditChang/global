#ifndef CITCOMS_W85_RESERVOIR_H
#define CITCOMS_W85_RESERVOIR_H

/* Read-only, accepted-step diagnostics included by Pices.c. Values are
 * per sampled step, never extrapolated over the unsampled interval. Each
 * element belongs to a single rank. Its nodal masses can be summed directly
 * across shared nodes. No solver field or time controller is modified. */
#include <limits.h>
#include <errno.h>
#include "CBF_face_geometry.h"
#include "material_properties.h"
#include "phase_change.h"

enum { WR_BANDS=6, WR_FACES=5, WR_BINS=7 };
static const double wr_target[WR_FACES]={200,410,660,1500,2200};
static const double wr_ta_bound[WR_BINS]={0,60,80,105,130,190,200};
enum {
    WR_ENTRY=PD_NVALUES, WR_LAST, WR_ADVECTED, WR_TA_POS, WR_TA_NEG,
    WR_TA_REBASE, WR_TA_AFTER,
    WR_NLEDGER
};
enum { WR_VOL, WR_TEMP, WR_MASS, WR_CAP, WR_SENS, WR_NINV };
enum { WR_ALL, WR_C24, WR_OTHER, WR_C21, WR_NREG };
enum { WR_K, WR_KT, WR_KC, WR_RAD, WR_VIS, WR_THERM, WR_MOVE, WR_NPART };
enum { WR_BIN_K=5, WR_OVER=5000/WR_BIN_K };
enum { WR_AREA, WR_VR, WR_ADV, WR_BACKGROUND, WR_DEEP, WR_SHALLOW, WR_NFACE };
enum {
    WR_WEIGHT, WR_PRE, WR_POST, WR_POS, WR_NEG, WR_COUNT, WR_ACTIVE,
    WR_ALPHA, WR_NTA
};

struct W85_res_data {
    double ledger[WR_BANDS][WR_NLEDGER];
    double inventory[2][WR_BANDS][WR_NREG][WR_NINV];
    double part[WR_BANDS][WR_NREG][WR_NPART];
    double hist[WR_BANDS][WR_NREG][WR_OVER+1];
    double face[WR_FACES][WR_NFACE];
    double ta[WR_BINS][WR_NTA];
};
static struct {
    int enabled,interval,configured,first;
    double r[WR_BANDS+1];
    double maxima[WR_BANDS][WR_NREG];
    struct W85_prev { double c, c21, sensible; } *prev;
    struct W85_res_data local;
} wr;

static int w85_res_band(struct All_variables *E,int e)
{
    double r=.5*(E->sx[1][3][E->ien[1][e].node[1]]+
                 E->sx[1][3][E->ien[1][e].node[5]]);
    int b=0;
    while(b<WR_FACES && r<wr.r[b+1])b++;
    return b;
}

static int w85_res_ta_bin(double depth)
{
    int b=0;
    while(b+1<WR_BINS && depth>=wr_ta_bound[b+1])b++;
    return b;
}

/* Stage energy uses exactly the element-lumped, phase-dependent frozen
 * capacity in energy(). A change of that capacity at fixed T is separate. */
static void w85_res_stage(struct All_variables *E,const double *T,int slot)
{
    int e,a;
    for(e=1;e<=E->lmesh.nel;e++) {
        double v=0;
        for(a=1;a<=8;a++)
            v+=E->pices.emass[e*8+a-1]*T[E->ien[1][e].node[a]];
        wr.local.ledger[w85_res_band(E,e)][slot]+=v;
    }
}

/* Resolve target surfaces to actual FE radii once. The upper face of the
 * deeper row supplies each advective area exactly once, including MPI seams. */
static void w85_res_configure(struct All_variables *E)
{
    int n,j;
    double near[WR_FACES],distance[WR_FACES],candidate[WR_FACES];
    wr.configured=1;
    if(E->parallel.me==0) {
        const char *s=getenv("PICES_W85_RESERVOIR_INTERVAL");
        if(s && *s) {
            char *end;
            long interval;
            errno=0;interval=strtol(s,&end,10);
            if(errno || end==s || *end || interval<0 || interval>INT_MAX)
                pices_fail(E,"invalid PICES_W85_RESERVOIR_INTERVAL");
            wr.interval=(int)interval;
        }
    }
    MPI_Bcast(&wr.interval,1,MPI_INT,0,E->parallel.world);
    if(!wr.interval)return;
    wr.first=1;
    if(!E->pices.eba || !E->refstate.Tref || !E->pices.emass)
        pices_fail(E,"W85 reservoir needs initialized EBA with Tref");
    for(j=0;j<WR_FACES;j++) {
        double r=E->sphere.ro-wr_target[j]/E->data.radius_km;
        near[j]=DBL_MAX;
        for(n=1;n<=E->lmesh.noz;n++)
            near[j]=fmin(near[j],fabs(E->sx[1][3][n]-r));
    }
    MPI_Allreduce(near,distance,WR_FACES,MPI_DOUBLE,MPI_MIN,E->parallel.world);
    for(j=0;j<WR_FACES;j++) {
        double r=E->sphere.ro-wr_target[j]/E->data.radius_km;
        candidate[j]=0;
        for(n=1;n<=E->lmesh.noz;n++)
            if(fabs(fabs(E->sx[1][3][n]-r)-distance[j])<1.e-12)
                candidate[j]=fmax(candidate[j],E->sx[1][3][n]);
    }
    MPI_Allreduce(candidate,wr.r+1,WR_FACES,MPI_DOUBLE,MPI_MAX,E->parallel.world);
    wr.r[0]=E->sphere.ro;
    wr.r[WR_BANDS]=E->sphere.ri;
    if(E->parallel.me==0)
        fprintf(E->fp,"W85_RESERVOIR_CONFIG interval=%d bands=%d faces=%d bins=%d c24_available=%d sensible_reference=Tref sampled_step_only=1\n",
                wr.interval,WR_BANDS,WR_FACES,WR_BINS,
                E->composition.on && E->composition.ncomp>=24);
}

static void w85_res_begin(struct All_variables *E,const double *T)
{
    if(!wr.configured)w85_res_configure(E);
    wr.enabled=wr.interval && (wr.first || E->monitor.solution_cycles%wr.interval==0);
    if(!wr.enabled)return;
    wr.first=0;
    memset(&wr.local,0,sizeof(wr.local));
    memset(wr.maxima,0,sizeof(wr.maxima));
    wr.prev=calloc((size_t)E->lmesh.nel+1,sizeof(*wr.prev));
    if(!wr.prev)pices_fail(E,"W85 inventory scratch allocation failed");
    w85_res_stage(E,T,WR_ENTRY);
}

/* Independent sensible inventory at Q1 Gauss points. Interpolate rho,
 * Cp and Tref separately. C24 is the same element concentration used by
 * the conductivity prefactor. Time evolution includes moving C24 fractions. */
static void w85_res_inventory(struct All_variables *E,const double *T,int end)
{
    struct Shape_function GN;
    struct Shape_function_dx dx;
    struct Shape_function_dA omega;
    double rtf[4][9];
    int e,a,g,i,j;
    for(e=1;e<=E->lmesh.nel;e++) {
        int b=w85_res_band(E,e);
        double cell[WR_NINV]={0};
        double c=(E->composition.on && E->composition.ncomp>=24)?
                  E->composition.comp_el[1][23][e]:0.0;
        double c21=E->viscosity.ulvz_thickness_km>0 ? E->composition.comp_el[1][20][e] : 0.;
        const double factor[WR_NREG]={1,c,fmax(0.,1.-c-c21),c21};
        double kc=0,pref=0;
        if(end) {
            kc=conductivity_element_composition_factor(E,1,e);
            pref=conductivity_element_prefactor(E,1,e,E->control.reference_conductivity);
        }
        get_global_shape_fn(E,e,&GN,&dx,&omega,0,1,rtf,E->mesh.levmax,1);
        for(g=1;g<=8;g++) {
            double rho=0,cp=0,t=0,ref=0,w=omega.vpt[g]*g_point[g].weight[2];
            for(a=1;a<=8;a++) {
                int n=E->ien[1][e].node[a],iz=(n-1)%E->lmesh.noz+1;
                double N=E->N.vpt[GNVINDEX(a,g)];
                rho+=N*E->refstate.rho[iz];
                cp+=N*E->refstate.heat_capacity[iz];
                ref+=N*E->refstate.Tref[iz];
                t+=N*T[n];
            }
            cell[WR_VOL]+=w;
            cell[WR_TEMP]+=w*t;
            cell[WR_MASS]+=w*rho;
            cell[WR_CAP]+=w*rho*cp;
            cell[WR_SENS]+=w*rho*cp*(t-ref);
            if(end) {
                /* Endpoint properties, as in Profile_output.c. The solver's
                 * gp_k cache still contains the frozen pre-update values. */
                double kelvin=E->data.Ttop+E->data.ref_temperature*t;
                double kt=conductivity_temperature_factor(E,t);
                double k=pref*kt*E->data.k0;
                int bin=kelvin>=WR_OVER*WR_BIN_K ? WR_OVER : (int)(kelvin/WR_BIN_K);
                if(E->control.pPv_enabled && E->control.pPv_k_ratio!=1.)
                    k*=pPv_conductivity_factor(E,pPv_fraction_at_gp(E,1,e,g,t));
                if(E->control.ulvz_k_W_mK>0.)
                    k=ulvz_conductivity(k,c21,E->control.ulvz_k_W_mK);
                for(j=0;j<WR_NREG;j++)if(factor[j]>0) {
                    double vol=factor[j]*w;
                    double *part=wr.local.part[b][j];
                    part[WR_K]+=vol*k;
                    part[WR_KT]+=vol*kt;
                    part[WR_KC]+=vol*kc;
                    wr.local.hist[b][j][bin]+=vol;
                    wr.maxima[b][j]=fmax(wr.maxima[b][j],kelvin);
                }
            }
        }
        if(!end) {
            wr.prev[e].c=c;
            wr.prev[e].c21=c21;
            wr.prev[e].sensible=cell[WR_SENS];
        } else {
            /* Symmetric product rule per element. This splits a changing
             * weighted inventory without attributing composition transport
             * to a thermal source. Heat uses the post-transport fractions. */
            const double *q=diagnostics.q+e*PD_NQ;
            double old[WR_NREG]={1,wr.prev[e].c,
                fmax(0.,1.-wr.prev[e].c-wr.prev[e].c21),wr.prev[e].c21};
            double s0=wr.prev[e].sensible,s1=cell[WR_SENS];
            for(j=0;j<WR_NREG;j++) {
                double *part=wr.local.part[b][j];
                part[WR_THERM]+=.5*(factor[j]+old[j])*(s1-s0);
                part[WR_MOVE]+=.5*(factor[j]-old[j])*(s1+s0);
                part[WR_RAD]+=factor[j]*q[PD_INTERNAL];
                part[WR_VIS]+=factor[j]*q[PD_VISC];
            }
        }
        for(j=0;j<WR_NREG;j++)for(i=0;i<WR_NINV;i++)
            wr.local.inventory[end][b][j][i]+=factor[j]*cell[i];
    }
}

/* Independent face estimates before particle motion. Area-lumped Q1 estimates
 * do not define the discrete particle flux. Both conductive estimates use
 * the adjacent cell's own pre-transport k and radial slope (outward positive). */
static void w85_res_faces(struct All_variables *E,const double *T)
{
    int e,j,a,d,side;
    double shift=(double)E->data.Ttop/E->data.ref_temperature;
    for(e=1;e<=E->lmesh.nel;e++) {
        double low=E->sx[1][3][E->ien[1][e].node[1]];
        double high=E->sx[1][3][E->ien[1][e].node[5]];
        for(j=0;j<WR_FACES;j++)for(side=0;side<2;side++) {
            double *f=wr.local.face[j],x[4][3],area[4],k=0;
            if(fabs((side?high:low)-wr.r[j+1])>1.e-10)continue;
            for(a=0;a<8;a++)k+=E->pices.gp_k[e*8+a]/8;
            for(a=0;a<4;a++)for(d=0;d<3;d++)
                x[a][d]=E->x[1][d+1][E->ien[1][e].node[1+a+4*side]];
            CBF_face_gll_mass(x,area);
            for(a=0;a<4;a++) {
                int n=E->ien[1][e].node[5+a],m=E->ien[1][e].node[1+a];
                f[side?WR_DEEP:WR_SHALLOW]-=area[a]*k*(T[n]-T[m])/(high-low);
                if(side) {
                    int z=(n-1)%E->lmesh.noz+1;
                    double cap=E->refstate.rho[z]*E->refstate.heat_capacity[z];
                    double v=E->sphere.cap[1].V[3][n];
                    f[WR_AREA]+=area[a];
                    f[WR_VR]+=area[a]*v;
                    f[WR_ADV]+=area[a]*cap*(T[n]+shift)*v;
                    f[WR_BACKGROUND]+=area[a]*cap*(T[n]+shift);
                }
            }
        }
    }
}

static void w85_res_before(struct All_variables *E,const double *T)
{
    if(!wr.enabled)return;
    w85_res_stage(E,T,PD_BEFORE);
    w85_res_inventory(E,T,0);
    w85_res_faces(E,T);
}

static void w85_res_remap(struct All_variables *E,const double *T)
{
    int b;
    if(!wr.enabled)return;
    w85_res_stage(E,T,WR_ADVECTED);
    for(b=0;b<WR_BANDS;b++) {
        double *l=wr.local.ledger[b];
        l[PD_REMAP]=l[WR_ADVECTED]-l[PD_BEFORE];
        l[WR_LAST]=l[WR_ADVECTED];
    }
}

/* Signed TA is the projected grid correction alone, on the same capacity
 * before and after relaxation. Particle alpha is a separate count statistic.
 * The shallow bins use actual node/particle depth, not the reservoir cuts. */
static void w85_res_ta(struct All_variables *E,const double *before,
                       const double *projected,const double *g,
                       double active,const double *particle_fraction)
{
    int b,e,a,p;
    double pre[WR_BANDS]={0};
    if(!wr.enabled)return;
    for(e=1;e<=E->lmesh.nel;e++) {
        double *l;
        b=w85_res_band(E,e);l=wr.local.ledger[b];
        for(a=1;a<=8;a++) {
            int n=E->ien[1][e].node[a];
            double depth=(E->sphere.ro-E->sx[1][3][n])*E->data.radius_km;
            double *bin=wr.local.ta[w85_res_ta_bin(depth)];
            double m=E->pices.emass[e*8+a-1];
            double base=active>0?projected[n]:before[n];
            double delta=active>0?m*(g[n]-base):0;
            pre[b]+=m*before[n];
            l[PD_RECON]+=m*(base-before[n]);
            l[WR_TA_POS]+=fmax(delta,0);
            l[WR_TA_NEG]+=fmin(delta,0);
            l[WR_TA_AFTER]+=m*g[n];
            bin[WR_WEIGHT]+=m;bin[WR_PRE]+=m*base;bin[WR_POST]+=m*g[n];
            bin[WR_POS]+=fmax(delta,0);bin[WR_NEG]+=fmin(delta,0);
        }
    }
    for(b=0;b<WR_BANDS;b++) {
        double *l=wr.local.ledger[b];
        l[WR_TA_REBASE]=pre[b]-l[WR_LAST];
        l[PD_REBASE]+=l[WR_TA_REBASE];
        l[WR_LAST]=l[WR_TA_AFTER];
    }
    if(particle_fraction)for(p=1;p<=E->trace.ntracers[1];p++) {
        double depth=(E->sphere.ro-E->trace.basicq[1][2][p])*E->data.radius_km;
        double *bin=wr.local.ta[w85_res_ta_bin(depth)];
        bin[WR_COUNT]+=1;
        if(particle_fraction[p]>0)bin[WR_ACTIVE]+=1;
        bin[WR_ALPHA]+=particle_fraction[p];
    }
}

/* Called after accepting ds. Trial checks leave the frozen mass in place. */
static void w85_res_heat(struct All_variables *E,const double *old,const double *g,
                         const double *rhs,double ds)
{
    int b,e,a;
    double pre[WR_BANDS]={0},post[WR_BANDS]={0};
    if(!wr.enabled)return;
    for(e=1;e<=E->lmesh.nel;e++) {
        double *l;
        b=w85_res_band(E,e);l=wr.local.ledger[b];
        for(a=1;a<=8;a++) {
            int n=E->ien[1][e].node[a];
            double m=E->pices.emass[e*8+a-1];
            pre[b]+=m*old[n];post[b]+=m*g[n];
            l[PD_HEAT]+=m*(g[n]-old[n]);
            if(fixed(E,n))l[PD_BOUNDARY]-=ds*m/E->pices.mass[n]*rhs[n];
        }
    }
    for(b=0;b<WR_BANDS;b++) {
        double *l=wr.local.ledger[b];
        l[PD_REBASE]+=pre[b]-l[WR_LAST];
        l[WR_LAST]=post[b];
    }
}

static double w85_res_mean_K(struct All_variables *E,double sum,double weight)
{
    /* Absent partitions have zero volume/weight and a zero placeholder. */
    return weight>0?E->data.Ttop+E->data.ref_temperature*(sum/weight):0;
}

/* Return the lower edge of the volume-weighted percentile bin.
 * 5000 K denotes a right-censored bin. Empty regions have volume zero. */
static double w85_res_percentile(const double *hist,double volume,double fraction)
{
    int i;
    double sum=0;
    for(i=0;i<WR_OVER;i++) {
        sum+=hist[i];
        if(sum>=volume*fraction)return i*WR_BIN_K;
    }
    return WR_OVER*WR_BIN_K;
}

static void w85_res_finish(struct All_variables *E,const double *T,const double *v)
{
    if(!wr.enabled)return;
    static const int terms[]={
        PD_BEFORE,PD_AFTER,PD_REMAP,PD_REBASE,PD_HEAT,PD_BOUNDARY,PD_TASTORE,
        PD_RECON,PD_QINTERNAL,PD_QADI,PD_QVISC,PD_QPHASE,PD_QRAW
    };
    /* "other" is the remainder after both protected flavors. Preserve
     * the three original output rows when the basal split is disabled. */
    static const char *prefix[WR_NREG]={"","c24_","other_","c21_"};
    static const char *names[WR_NREG]={"all","c24","other","c21"};
    const int regions=E->viscosity.ulvz_thickness_km>0 ? WR_NREG : WR_C21;
    static struct W85_res_data total;
    double maxima[WR_BANDS][WR_NREG];
    double sums[PD_NVALUES]={0},difference=0,partition=0,stage_error=0;
    double sign_error=0,bin_ta=0;
    int b,e,i,j,step=E->monitor.solution_cycles;
    double R=E->data.radius_km*1000.0,km3=R*R*R/1.e9;
    double mass=E->data.rho0*R*R*R;
    double cap=mass*E->data.Cp0,sensible=cap*E->data.ref_temperature;
    double dt_s=v[PD_DT]*E->data.scalet*1.e6*365.25*86400;
    double vel=E->data.kappa0/R,tw=E->data.k0*R*E->data.ref_temperature*1.e-12;
    w85_res_stage(E,T,PD_AFTER);
    w85_res_inventory(E,T,1);
    free(wr.prev);wr.prev=NULL;
    /* diagnostics.q is still integrated over volume and accepted time here.
     * Rejected trials do not contribute. The phase term is pressure-only. */
    for(e=1;e<=E->lmesh.nel;e++) {
        const double *q=diagnostics.q+e*PD_NQ;
        double *l=wr.local.ledger[w85_res_band(E,e)];
        l[PD_QINTERNAL]+=q[PD_INTERNAL];
        l[PD_QADI]+=q[PD_ADI];
        l[PD_QVISC]+=q[PD_VISC];
        l[PD_QPHASE]+=q[PD_PHASE];
        l[PD_QRAW]+=q[PD_RAW];
        l[PD_TASTORE]+=q[PD_TA];
    }
    /* Contiguous arrays of doubles. One SUM and one MAX per sampled step. */
    MPI_Reduce(&wr.local,&total,(int)(sizeof(total)/sizeof(double)),
               MPI_DOUBLE,MPI_SUM,0,E->parallel.world);
    MPI_Reduce(wr.maxima,maxima,WR_BANDS*WR_NREG,MPI_DOUBLE,MPI_MAX,0,E->parallel.world);
    if(E->parallel.me!=0)return;
    for(b=0;b<WR_BANDS;b++) {
        double *l=total.ledger[b];
        double top=(E->sphere.ro-wr.r[b])*E->data.radius_km;
        double bottom=(E->sphere.ro-wr.r[b+1])*E->data.radius_km;
        double residual=l[PD_AFTER]-l[PD_BEFORE]-l[PD_REMAP]-l[PD_REBASE]
            -l[PD_RECON]-l[PD_TASTORE]-l[PD_HEAT];
        /* A band may exchange heat at interior FE nodes even if the global
         * heat residual vanishes. This value is not a local solver error. */
        double exchange=l[PD_HEAT]-l[PD_QINTERNAL]-l[PD_QVISC]+l[PD_QADI]
            +l[PD_QPHASE]-l[PD_BOUNDARY];
        stage_error=fmax(stage_error,fabs(residual));
        sign_error=fmax(sign_error,fabs(l[WR_TA_POS]+l[WR_TA_NEG]-l[PD_TASTORE]));
        fprintf(E->fp,"W85_LEDGER step=%d band=%d dt_nd=%.17g energy_scale_J=%.17g",
                step,b,v[PD_DT],v[PD_ENERGY_SCALE]);
        for(i=0;i<(int)(sizeof(terms)/sizeof(terms[0]));i++) {
            int term=terms[i];
            sums[term]+=l[term];
            fprintf(E->fp," %s=%.17g",pices_diagnostic_names[term],l[term]);
        }
        fprintf(E->fp," interstep_rebase_nd=%.17g after_remap_nd=%.17g ta_rebase_nd=%.17g"
                " after_ta_nd=%.17g ta_positive_nd=%.17g ta_negative_nd=%.17g"
                " heat_exchange_nd=%.17g stage_residual_nd=%.17g\n",
                l[PD_BEFORE]-l[WR_ENTRY],l[WR_ADVECTED],l[WR_TA_REBASE],
                l[WR_TA_AFTER],l[WR_TA_POS],l[WR_TA_NEG],exchange,residual);
        fprintf(E->fp,"W85_RESERVOIR step=%d band=%d top_km=%.9g bottom_km=%.9g dt_s=%.17g",
                step,b,top,bottom,dt_s);
        for(j=0;j<regions;j++) {
            const double *initial=total.inventory[0][b][j];
            const double *final=total.inventory[1][b][j];
            const char *p=prefix[j];
            double change=(final[WR_SENS]-initial[WR_SENS])*sensible;
            fprintf(E->fp," %svolume_km3=%.17g %sT_K=%.17g %smass_kg=%.17g"
                    " %scapacity_J_K=%.17g %ssensible_J=%.17g %sdelta_sensible_J=%.17g"
                    " %ssensible_TW=%.17g %sinitial_volume_km3=%.17g %sinitial_T_K=%.17g",
                    p,final[WR_VOL]*km3,p,w85_res_mean_K(E,final[WR_TEMP],final[WR_VOL]),
                    p,final[WR_MASS]*mass,p,final[WR_CAP]*cap,p,final[WR_SENS]*sensible,
                    p,change,p,change/dt_s*1.e-12,p,initial[WR_VOL]*km3,
                    p,w85_res_mean_K(E,initial[WR_TEMP],initial[WR_VOL]));
        }
        fprintf(E->fp,"\n");
        for(j=0;j<regions;j++) {
            const double *u=total.part[b][j],*hist=total.hist[b][j];
            double vol=total.inventory[1][b][j][WR_VOL];
            double inv=vol>0?1./vol:0;
            fprintf(E->fp,"W85_PARTITION step=%d band=%d region=%s stage=endpoint_gp"
                    " k_W_m_K=%.17g kT=%.17g kC=%.17g"
                    " T_p95_bin_lo_K=%.9g T_p99_bin_lo_K=%.9g T_max_gp_K=%.17g"
                    " bin_K=%d overflow_K=%d overflow_fraction=%.17g"
                    " internal_input_nd=%.17g viscous_input_nd=%.17g"
                    " delta_temperature_J=%.17g delta_composition_J=%.17g\n",
                    step,b,names[j],u[WR_K]*inv,u[WR_KT]*inv,u[WR_KC]*inv,
                    w85_res_percentile(hist,vol,.95),w85_res_percentile(hist,vol,.99),
                    maxima[b][j],WR_BIN_K,WR_OVER*WR_BIN_K,hist[WR_OVER]*inv,
                    u[WR_RAD],u[WR_VIS],u[WR_THERM]*sensible,u[WR_MOVE]*sensible);
        }
        for(j=0;j<2;j++)for(i=0;i<WR_NINV;i++)
            partition=fmax(partition,fabs(total.inventory[j][b][WR_ALL][i]-
                      total.inventory[j][b][WR_C24][i]-total.inventory[j][b][WR_OTHER][i]-
                      total.inventory[j][b][WR_C21][i]));
    }
    /* Pool histograms at the root. A mean of layer percentiles would
     * not recover a percentile of the entire partition. */
    for(j=0;j<regions;j++) {
        double hist[WR_OVER+1]={0},vol=0,maximum=0;
        for(b=0;b<WR_BANDS;b++) {
            vol+=total.inventory[1][b][j][WR_VOL];
            maximum=fmax(maximum,maxima[b][j]);
            for(i=0;i<=WR_OVER;i++)hist[i]+=total.hist[b][j][i];
        }
        fprintf(E->fp,"W85_PARTITION_GLOBAL step=%d region=%s volume_km3=%.17g"
                " T_p95_bin_lo_K=%.9g T_p99_bin_lo_K=%.9g T_max_gp_K=%.17g"
                " bin_K=%d overflow_K=%d overflow_fraction=%.17g\n",
                step,names[j],vol*km3,w85_res_percentile(hist,vol,.95),
                w85_res_percentile(hist,vol,.99),maximum,WR_BIN_K,WR_OVER*WR_BIN_K,
                vol>0?hist[WR_OVER]/vol:0);
    }
    for(i=0;i<(int)(sizeof(terms)/sizeof(terms[0]));i++) {
        int term=terms[i];
        difference=fmax(difference,fabs(sums[term]-v[term]));
    }
    for(i=0;i<WR_FACES;i++) {
        const double *f=total.face[i];
        double speed=f[WR_AREA]>0?f[WR_VR]/f[WR_AREA]:0;
        double background=speed*f[WR_BACKGROUND];
        fprintf(E->fp,"W85_INTERFACE step=%d face=%d stage=before_transport"
                " requested_km=%.9g depth_km=%.9g area_m2=%.17g vr_mm_yr=%.17g"
                " volume_out_m3_s=%.17g advective_TW=%.17g background_TW=%.17g"
                " covariance_TW=%.17g conductive_deeper_TW=%.17g conductive_shallower_TW=%.17g\n",
                step,i,wr_target[i],(E->sphere.ro-wr.r[i+1])*E->data.radius_km,
                f[WR_AREA]*R*R,speed*vel*(1000.*365.25*86400.),
                f[WR_VR]*vel*R*R,f[WR_ADV]*tw,background*tw,(f[WR_ADV]-background)*tw,
                f[WR_DEEP]*tw,f[WR_SHALLOW]*tw);
    }
    for(i=0;i<WR_BINS;i++) {
        const double *t=total.ta[i];
        double bottom=(i+1<WR_BINS)?wr_ta_bound[i+1]:(E->sphere.ro-E->sphere.ri)*E->data.radius_km;
        bin_ta+=t[WR_POS]+t[WR_NEG];
        fprintf(E->fp,"W85_TA step=%d bin=%d top_km=%.9g bottom_km=%.9g"
                " T_before_K=%.17g T_after_K=%.17g capacity_nd=%.17g"
                " ta_positive_nd=%.17g ta_negative_nd=%.17g particle_count=%.0f"
                " active_count=%.0f alpha_mean=%.17g alpha_active_mean=%.17g\n",
                step,i,wr_ta_bound[i],bottom,w85_res_mean_K(E,t[WR_PRE],t[WR_WEIGHT]),
                w85_res_mean_K(E,t[WR_POST],t[WR_WEIGHT]),t[WR_WEIGHT],t[WR_POS],t[WR_NEG],
                t[WR_COUNT],t[WR_ACTIVE],t[WR_COUNT]>0?t[WR_ALPHA]/t[WR_COUNT]:0,
                t[WR_ACTIVE]>0?t[WR_ALPHA]/t[WR_ACTIVE]:0);
    }
    fprintf(E->fp,"W85_RESERVOIR_CHECK step=%d max_ledger_diff_nd=%.17g partition_diff_nd=%.17g"
            " max_stage_residual_nd=%.17g ta_sign_diff_nd=%.17g ta_bin_diff_nd=%.17g\n",
            step,difference,partition,stage_error,sign_error,fabs(bin_ta-v[PD_TASTORE]));
}
#endif
