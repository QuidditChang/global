/* Read-only checks for 3-D EBA PICES (one cap per rank).
 * Include after phase_change.h. Define W85_PHASE_HEAT_HOOKS in Pices.c only.
 * The probe neither caches values for the solver nor changes its quadrature.
 * Environment policy is broadcast once per translation unit by rank zero. */
#ifndef CITCOMS_W85_PHASE_H
#define CITCOMS_W85_PHASE_H
#include <stdlib.h>
#include <limits.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int w85_phase_due(struct All_variables *E)
{
    static int interval = -1;
    if (!E->pices.enabled || !E->pices.eba) return 0;
    if (interval < 0) {
        interval = 0;
        if (E->parallel.me == 0) {
            const char *s = getenv("PICES_W85_PHASE_INTERVAL");
            if (s && *s) {
                char *tail;
                long i = strtol(s,&tail,10);
                if (*tail || i < 0 || i > INT_MAX) {
                    fprintf(stderr,"Expected PICES_W85_PHASE_INTERVAL to be a non-negative integer\n");
                    MPI_Abort(E->parallel.world,72);
                }
                interval = (int)i;
            }
        }
        MPI_Bcast(&interval,1,MPI_INT,0,E->parallel.world);
    }
    return interval && E->sphere.caps_per_proc == 1 &&
           E->monitor.solution_cycles % interval == 0;
}

static double *w85_phase_array(struct All_variables *E,size_t n)
{
    double *v = (double *)calloc(n,sizeof(double));
    if (!v) {
        fprintf(stderr,"W85 phase audit allocation failed on rank %d\n",E->parallel.me);
        MPI_Abort(E->parallel.world,72);
    }
    return v;
}

/* A cold, near-reference and hot column at the nearest node to each anchor.
 * Cartesian partition order in Full_parallel_related.c: z varies fastest.
 * All ranks on a vertical stack use the same horizontal node index. Drop
 * duplicated radial interfaces. Write repeated selections just once. */
static void w85_phase_columns(struct All_variables *E,const double *t,
                              const double *after,double ds,int visit)
{
    enum { NS=3*PHASE_TRANSITIONS, NF=9+2*PHASE_TRANSITIONS };
    struct { double value; int col; } wish[NS],chosen[NS];
    int i,j,n,k,m,ix,count,nphase=phase_change_count(E),noz=E->lmesh.noz;
    int ncol=E->lmesh.nno/noz, stack=E->parallel.me/E->parallel.nprocz;
    int ids[NS],nz=E->mesh.noz;
    double dist[PHASE_TRANSITIONS],best[PHASE_TRANSITIONS];
    double *data,*all;
    const char *stage=after?"heat":"buoy";
    for (i=0;i<3*nphase;i++) {wish[i].value=DBL_MAX;wish[i].col=INT_MAX;}
    for (j=0;j<nphase;j++) {
        dist[j]=DBL_MAX;
        for (k=1;k<=noz;k++)
            dist[j]=fmin(dist[j],fabs(E->sphere.ro-E->sx[1][3][k]-E->control.phase[j].depth));
    }
    MPI_Allreduce(dist,best,nphase,MPI_DOUBLE,MPI_MIN,E->parallel.world);
    for (k=1;k<=noz;k++) for (j=0;j<nphase;j++) {
        if (fabs(E->sphere.ro-E->sx[1][3][k]-E->control.phase[j].depth)>best[j]+1.e-7)
            continue;
        for (i=0;i<ncol;i++) {
            double a=t[i*noz+k]-E->refstate.Tref[k];
            double score[3]={a,fabs(a),-a};
            for (m=0;m<3;m++) {
                ix=3*j+m;
                if (score[m]<wish[ix].value) {
                    wish[ix].value=score[m];
                    wish[ix].col=stack*ncol+i;
                }
            }
        }
    }
    MPI_Allreduce(wish,chosen,3*nphase,MPI_DOUBLE_INT,MPI_MINLOC,E->parallel.world);
    count=0;
    for (i=0;i<3*nphase;i++) {
        if (chosen[i].col==INT_MAX) continue;
        for (m=0;m<count;m++) if (ids[m]==chosen[i].col) break;
        if (m==count) ids[count++]=chosen[i].col;
    }
    if (!count) return;
    data=w85_phase_array(E,count*nz*NF);
    all=w85_phase_array(E,count*nz*NF);
    for (i=0;i<count;i++) {
        if (ids[i]/ncol!=stack) continue;
        for (k=1;k<=noz;k++) {
            double *row;
            if (k==1 && E->lmesh.nzs>1) continue;
            n=(ids[i]%ncol)*noz+k;
            row=data+NF*(i*nz+E->lmesh.nzs+k-2);
            row[0]=E->sphere.ro-E->sx[1][3][n];
            row[1]=t[n]; row[2]=E->refstate.Tref[k]; row[3]=E->refstate.rho[k];
            row[4]=E->refstate.gravity[k]; row[5]=E->sphere.cap[1].V[3][n];
            row[6]=after?after[n]-t[n]:0;
            row[7]=E->sx[1][1][n]; row[8]=E->sx[1][2][n];
            /* Use the actual single-precision cache and solver arithmetic. */
            if (!after) for (j=0;j<nphase;j++) {
                float x=E->phase_B[j][1][n], ra=E->control.phase[j].Ra;
                row[9+2*j]=x;
                row[10+2*j]=row[4]*(j<LEGACY_PHASE_TRANSITIONS?
                    (double)(-ra*(x-phase_change_reference_fraction(E,j,1,n))):
                    -ra*phase_change_density_fraction(E,j,1,n,x));
            }
        }
    }
    MPI_Reduce(data,all,count*nz*NF,MPI_DOUBLE,MPI_SUM,0,E->parallel.world);
    if (E->parallel.me==0) {
        fprintf(E->fp,"W85_PHASE_COLUMNS step=%d stage=%s w70_order=4 visit=%d ncol=%d nz=%d nphase=%d ds_nd=%.17g R_km=%.17g Ttop_nd=%.17g scale_K=%.17g\n",
            E->monitor.solution_cycles,stage,visit,count,nz,nphase,ds,
            E->data.radius_km,E->control.surface_temp,E->data.ref_temperature);
        for (j=0;j<nphase;j++) {
            const struct Phase_transition *p=&E->control.phase[j];
            fprintf(E->fp,"W85_PHASE_PARAM phase=%d depth=%.17g gamma=%.17g transT=%.17g inv_width=%.17g entropy=%.17g Ra=%.17g\n",
                    j,p->depth,p->clapeyron,p->transT,p->inv_width,phase_change_entropy(E,j),p->Ra);
        }
        for (i=0;i<count;i++) {
            fprintf(E->fp,"W85_PHASE_COLUMN id=%d data=",ids[i]);
            for (k=0;k<nz;k++) {
                double *row=all+(i*nz+k)*NF;
                for (m=0;m<(after?9:9+2*nphase);m++)
                    fprintf(E->fp,"%s%.17g",m?",":(k?";":""),row[m]);
            }
            fprintf(E->fp,"\n");
        }
    }
    free(all);free(data);
}

#ifdef W85_PHASE_HEAT_HOOKS
/* Re-evaluate after acceptance, using exactly the frozen shape functions.
 * The GP increment sum N_a delta T_a is the concentrated mass storage
 * summed over nodes. The frozen thermal ledger already contains this term. */
enum { W85_PRESS, W85_CAP, W85_ABS_PRESS, W85_ABS_CAP, W85_ACTIVE, W85_NSUM };
struct W85PhaseHeat {
    int enabled,accepted;
    double sums[PHASE_TRANSITIONS][W85_NSUM],dx[PHASE_TRANSITIONS];
    double vol_dt,overlap[2],sensible,capmin,caperr;
};
static struct W85PhaseHeat w85_heat;
static void w85_phase_begin(struct All_variables *E)
{
    memset(&w85_heat,0,sizeof(w85_heat));
    w85_heat.enabled=w85_phase_due(E);
    w85_heat.capmin=DBL_MAX;
}

static void w85_phase_accept(struct All_variables *E,const double *old,
                             const double *g,double ds)
{
    struct W85PhaseHeat *h=&w85_heat;
    struct Shape_function GN;
    struct Shape_function_dx dx;
    struct Shape_function_dA omega;
    double rtf[4][9];
    int e,a,q,j,nphase;
    if (!h->enabled) return;
    nphase=phase_change_count(E);
    if (++h->accepted==1) w85_phase_columns(E,old,g,ds,1);
    for (e=1;e<=E->lmesh.nel;e++) {
        get_global_shape_fn(E,e,&GN,&dx,&omega,0,1,rtf,E->mesh.levmax,1);
        /* Sensible storage uses the unchanged 2 x 2 x 2 base mass. */
        for (q=1;q<=8;q++) {
            double rho=0.,cp=0.,delta=0.;
            for (a=1;a<=8;a++) {
                int n=E->ien[1][e].node[a],k=(n-1)%E->lmesh.noz+1;
                double N=E->N.vpt[GNVINDEX(a,q)];
                rho+=N*E->refstate.rho[k];
                cp+=N*E->refstate.heat_capacity[k];
                delta+=N*(g[n]-old[n]);
            }
            h->sensible+=omega.vpt[q]*g_point[q].weight[2]*rho*cp*delta;
        }
        /* Replay only accepted substeps. Accumulate individual phase
         * contributions before comparing to the assembled nodal ledger. */
        for (q=1;q<=16;q++) {
            struct W70HeatPoint frozen,after;
            int active[PHASE_TRANSITIONS]={0};
            double delta=0.,vol,capacity;
            w70_heat_point(E,e,q,&omega,rtf,old,&frozen);
            w70_heat_point(E,e,q,&omega,rtf,g,&after);
            vol=frozen.vol;
            capacity=frozen.rho*frozen.cp;
            for (a=1;a<=8;a++) {
                int n=E->ien[1][e].node[a];
                delta+=frozen.N[a]*(g[n]-old[n]);
            }
            h->vol_dt+=ds*vol;
            for (j=0;j<nphase;j++) {
                double x=frozen.X[j],c=frozen.C[j],pressure=frozen.P[j];
                h->dx[j]=fmax(h->dx[j],fabs(after.X[j]-x));
                active[j]=(x>=.1 && x<=.9);
                capacity+=c;
                h->sums[j][W85_PRESS]+=vol*pressure*ds;
                h->sums[j][W85_CAP]+=vol*c*delta;
                h->sums[j][W85_ABS_PRESS]+=vol*fabs(pressure)*ds;
                h->sums[j][W85_ABS_CAP]+=vol*fabs(c*delta);
                h->sums[j][W85_ACTIVE]+=vol*ds*active[j];
            }
            h->overlap[0]+=vol*ds*(active[0]&&active[1]);
            h->overlap[1]+=vol*ds*(active[1]&&active[2]);
            h->capmin=fmin(h->capmin,capacity);
            h->caperr=fmax(h->caperr,fabs(capacity-E->pices.gp_capacity[e*16+q-1]));
        }
    }
}

static void w85_phase_finish(struct All_variables *E,const double *ledger)
{
    struct W85PhaseHeat *h=&w85_heat;
    double sums[PHASE_TRANSITIONS][W85_NSUM],maxima[PHASE_TRANSITIONS+2];
    double stats[4],global[4],local[PHASE_TRANSITIONS+2],p=0,c=0;
    int j;
    if (!h->enabled) return;
    if (!E->parallel.me)
        fprintf(E->fp,"W70_PHASE_RULE step=%d phase_radial=4 sensible_radial=2 buoy_cache=nodal_proxy\n",
                E->monitor.solution_cycles);
    stats[0]=h->sensible;stats[1]=h->vol_dt;
    stats[2]=h->overlap[0];stats[3]=h->overlap[1];
    for(j=0;j<PHASE_TRANSITIONS;j++) local[j]=h->dx[j];
    local[PHASE_TRANSITIONS]=-h->capmin;
    local[PHASE_TRANSITIONS+1]=h->caperr;
    MPI_Reduce(h->sums,sums,PHASE_TRANSITIONS*W85_NSUM,MPI_DOUBLE,MPI_SUM,0,E->parallel.world);
    MPI_Reduce(stats,global,4,MPI_DOUBLE,MPI_SUM,0,E->parallel.world);
    MPI_Reduce(local,maxima,PHASE_TRANSITIONS+2,MPI_DOUBLE,MPI_MAX,0,E->parallel.world);
    if (E->parallel.me) return;
    for (j=0;j<phase_change_count(E);j++) {
        double *s=sums[j];
        p+=s[W85_PRESS];c+=s[W85_CAP];
        fprintf(E->fp,"W85_PHASE_HEAT step=%d phase=%d thermal=%d pressure_input_nd=%.17g capacity_storage_nd=%.17g sensible_input_nd=%.17g abs_pressure_nd=%.17g abs_capacity_nd=%.17g max_dX=%.17g active_vol_dt_fraction=%.17g\n",
            E->monitor.solution_cycles,j,phase_change_thermal_active(E,j),s[W85_PRESS],
            s[W85_CAP],s[W85_PRESS]-s[W85_CAP],s[W85_ABS_PRESS],s[W85_ABS_CAP],
            maxima[j],s[W85_ACTIVE]/global[1]);
    }
    fprintf(E->fp,"W85_PHASE_CHECK step=%d accepted=%d pressure_residual_nd=%.17g storage_residual_nd=%.17g sensible_storage_nd=%.17g min_capacity_nd=%.17g max_capacity_mismatch_nd=%.17g overlap410_520=%.17g overlap520_660=%.17g\n",
            E->monitor.solution_cycles,h->accepted,p-ledger[4],global[0]+c-ledger[0],global[0],
            -maxima[PHASE_TRANSITIONS],maxima[PHASE_TRANSITIONS+1],global[2]/global[1],global[3]/global[1]);
}

#else
extern void remove_horiz_ave2(struct All_variables *,double **);
static double *w85_frozen;
static int w85_visit;
static void w85_buoy_begin(struct All_variables *E,double **buoy)
{
    static int last_step=-1;
    if (!w85_phase_due(E)) return;
    if (last_step!=E->monitor.solution_cycles) {
        w85_visit=0;
        last_step=E->monitor.solution_cycles;
    }
    w85_visit++;
    w85_frozen=w85_phase_array(E,E->lmesh.nno+1);
    memcpy(w85_frozen+1,buoy[1]+1,E->lmesh.nno*sizeof(double));
}

/* W85_PHASE_BUOY is the nodal proxy. W70_MOMENTUM identifies the
 * directly integrated phase contributions used for Stokes assembly.
 * Compare the actual de-meaned field against an independent reconstruction
 * of the pre-phase input and each cached nodal phase. Diagnostic node RMS
 * includes rank-boundary duplicates; use max residual to check closure. */
static void w85_buoy_end(struct All_variables *E,double **buoy)
{
    double *term[NCS]={0},*total[NCS]={0};
    double stats[PHASE_TRANSITIONS+1]={0},sums[PHASE_TRANSITIONS+1];
    double maxima[PHASE_TRANSITIONS+2]={0},global[PHASE_TRANSITIONS+2];
    int i,j,nphase;
    if (!w85_frozen) return;
    nphase=phase_change_count(E);
    if(w85_visit==1) w85_phase_columns(E,E->T[1],NULL,0,w85_visit);
    total[1]=w85_frozen;
    term[1]=w85_phase_array(E,E->lmesh.nno+1);
    stats[PHASE_TRANSITIONS]=E->lmesh.nno;
    for (i=1;i<=E->lmesh.nno;i++)
        total[1][i]*=E->refstate.gravity[(i-1)%E->lmesh.noz+1];
    remove_horiz_ave2(E,total);
    for (j=0;j<nphase;j++) {
        float ra=E->control.phase[j].Ra;
        for (i=1;i<=E->lmesh.nno;i++) {
            float x=E->phase_B[j][1][i];
            double f=j<LEGACY_PHASE_TRANSITIONS?
                (double)(-ra*(x-phase_change_reference_fraction(E,j,1,i))):
                -ra*phase_change_density_fraction(E,j,1,i,x);
            term[1][i]=E->refstate.gravity[(i-1)%E->lmesh.noz+1]*f;
        }
        remove_horiz_ave2(E,term);
        for (i=1;i<=E->lmesh.nno;i++) {
            double f=term[1][i];
            total[1][i]+=f;
            maxima[j]=fmax(maxima[j],fabs(f));stats[j]+=f*f;
        }
    }
    for (i=1;i<=E->lmesh.nno;i++) {
        maxima[PHASE_TRANSITIONS]=fmax(maxima[PHASE_TRANSITIONS],fabs(buoy[1][i]));
        maxima[PHASE_TRANSITIONS+1]=fmax(maxima[PHASE_TRANSITIONS+1],fabs(buoy[1][i]-total[1][i]));
    }
    free(w85_frozen);w85_frozen=NULL;free(term[1]);
    MPI_Reduce(stats,sums,PHASE_TRANSITIONS+1,MPI_DOUBLE,MPI_SUM,0,E->parallel.world);
    MPI_Reduce(maxima,global,PHASE_TRANSITIONS+2,MPI_DOUBLE,MPI_MAX,0,E->parallel.world);
    if (E->parallel.me) return;
    for(j=0;j<nphase;j++)
        fprintf(E->fp,"W85_PHASE_BUOY step=%d visit=%d phase=%d node_rms_nd=%.17g max_abs_nd=%.17g max_total_nd=%.17g max_closure_nd=%.17g\n",
                E->monitor.solution_cycles,w85_visit,j,sqrt(sums[j]/sums[PHASE_TRANSITIONS]),
                global[j],global[PHASE_TRANSITIONS],global[PHASE_TRANSITIONS+1]);
}
#endif
#endif
