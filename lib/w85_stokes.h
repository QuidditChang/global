/* Rank-local W85 Stokes instrumentation. One timer stack per process, owned
 * by Drive_solvers.c. No collectives or reads of the clock while disabled. */
#ifndef W85_STOKES_H
#define W85_STOKES_H

#ifndef W85_STOKES_DRIVER
/* A zero-initialized weak hook keeps modules independently linkable on
 * Linux and Darwin. The driver's strong definition wins in a full build. */
#if defined(__GNUC__) || defined(__INTEL_COMPILER)
void (*w85_st_sink)(const char *) __attribute__((weak)) = 0;
#else
extern void (*w85_st_sink)(const char *);
#endif
static inline void w85_st_push(const char *name)
{
    if (w85_st_sink) w85_st_sink(name);
}
#else
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define W85_ST_MAX 48
struct w85_st_timer {
    const char *name;
    double inclusive, exclusive;
    int calls;
};
static struct {
    int active, count, depth;
    struct w85_st_timer timer[W85_ST_MAX];
    struct { int id; double start, children; } stack[W85_ST_MAX];
    FILE *stream;
} w85_st;

void (*w85_st_sink)(const char *) = NULL;

static void w85_stokes_event(const char *name)
{
    int id, depth;
    if (!w85_st.active) return;
    if (name) {
        for (id=0;id<w85_st.count;id++)
            if (!strcmp(name,w85_st.timer[id].name)) break;
        depth=w85_st.depth++;
        if (depth>=W85_ST_MAX || id>=W85_ST_MAX) abort();
        if (id==w85_st.count) w85_st.timer[w85_st.count++].name=name;
        w85_st.stack[depth].id=id;
        w85_st.stack[depth].children=0;
        w85_st.stack[depth].start=MPI_Wtime();
    } else {
        double end=MPI_Wtime(), elapsed;
        depth=--w85_st.depth;
        if (depth<0) abort();
        elapsed=end-w85_st.stack[depth].start;
        id=w85_st.stack[depth].id;
        w85_st.timer[id].inclusive+=elapsed;
        w85_st.timer[id].exclusive+=elapsed-w85_st.stack[depth].children;
        w85_st.timer[id].calls++;
        if (depth) w85_st.stack[depth-1].children+=elapsed;
    }
}
#define w85_st_push w85_stokes_event

static void w85_st_begin(struct All_variables *E)
{
    static int enabled=-1;
    if (enabled<0) {
        const char *v=getenv("PICES_TIMING");
        enabled=v && !strcmp(v,"1");
    }
    if (!enabled) return;
    if (!w85_st.stream) {
        const char *dir=getenv("PICES_TIMING_DIR");
        char path[1024];
        int n=snprintf(path,sizeof(path),"%s/stokes_rank_%04d.jsonl",
                       dir && *dir ? dir : "timing",E->parallel.me);
        if (n<0 || n>=(int)sizeof(path) || !(w85_st.stream=fopen(path,"w"))) {
            fprintf(stderr,"Cannot create W85 Stokes log on rank %d\n",E->parallel.me);
            MPI_Abort(E->parallel.world,73);
            return;
        }
    }
    memset(w85_st.timer,0,sizeof(w85_st.timer));
    w85_st.count=w85_st.depth=0;
    w85_st.active=1;
    w85_st_sink=w85_stokes_event;
    w85_st_push("stokes_total");
}

struct w85_st_node { int m, n; double metric; };

static void w85_st_candidate(struct w85_st_node *slot, int m, int n, double value)
{
    /* Negate minima on entry. Ties keep the first local node. */
    if (isfinite(value) && (!slot->n || value>slot->metric)) {
        slot->m=m;
        slot->n=n;
        slot->metric=value;
    }
}

static void w85_st_number(FILE *stream, double x)
{
    if (isfinite(x)) fprintf(stream,"%.17g",x);
    else fputs("null",stream);
}

/* Use the final nodal V (including prescribed velocities) and the same VI
 * as output_visc. VI is an interpolated diagnostic, not a GP coefficient. */
static void w85_st_write_node(struct All_variables *E, struct w85_st_node selected)
{
    FILE *f=w85_st.stream;
    int m=selected.m, n=selected.n, k, count, flavor24;
    const double deg=180./acos(-1.);
    double speed, eta, t, scale, longitude;
    if (!n) { fputs("null",f); return; }
    speed=0;
    for (k=1;k<=3;k++) {
        double v=E->sphere.cap[m].V[k][n];
        speed+=v*v;
    }
    speed=sqrt(speed);
    scale=E->data.scalev>0 ? E->data.scalev : NAN;
    t=E->T[m][n];
    eta=E->VI[E->mesh.levmax][m][n];
    longitude=fmod(E->sx[m][2][n]*deg,360.);
    count=E->composition.on && E->composition.comp_node[m] ? E->composition.ncomp : 0;
    flavor24=E->composition.ibuoy_type==1 ? 23 : 24;
    fprintf(f,"{\"cap\":%d,\"node\":%d",E->sphere.capid[m],n);
#define W85_FIELD(key,x) do { fputs(",\"" key "\":",f); w85_st_number(f,(x)); } while(0)
    W85_FIELD("lon_deg",longitude<0 ? longitude+360. : longitude);
    W85_FIELD("lat_deg",90.-E->sx[m][1][n]*deg);
    W85_FIELD("depth_km",(E->sphere.ro-E->sx[m][3][n])*E->data.radius_km);
    W85_FIELD("speed_nd",speed);
    W85_FIELD("speed_cm_yr",speed/scale);
    W85_FIELD("vr_cm_yr",E->sphere.cap[m].V[3][n]/scale);
    W85_FIELD("T_nd",t);
    W85_FIELD("T_K",E->data.Ttop+t*E->data.ref_temperature);
    W85_FIELD("Tref_K",E->refstate.Tref && E->lmesh.noz>0
              ? E->data.Ttop+E->refstate.Tref[1+(n-1)%E->lmesh.noz]*E->data.ref_temperature : NAN);
    W85_FIELD("eta_nd",eta);
    W85_FIELD("eta_Pa_s",eta*E->data.ref_viscosity);
    W85_FIELD("c24",count>flavor24 ? E->composition.comp_node[m][flavor24][n] : NAN);
#undef W85_FIELD
    fputs(",\"composition\":[",f);
    for (k=0;k<count;k++) {
        if (k) fputc(',',f);
        w85_st_number(f,E->composition.comp_node[m][k][n]);
    }
    fputs("]}",f);
}

static void w85_st_end(struct All_variables *E)
{
    static const char *names[]={"speed_max","T_min","T_max","eta_min","eta_max",
                                "interior_speed_max","interior_T_min","interior_T_max"};
    struct w85_st_node peak[8]={{0}};
    FILE *f=w85_st.stream;
    int i,m,n,invalid=0;
    if (!w85_st.active) return;
    w85_st_push("extrema_scan");
    for (m=1;m<=E->sphere.caps_per_proc;m++)
        for (n=1;n<=E->lmesh.nno;n++) {
            double v1=E->sphere.cap[m].V[1][n], v2=E->sphere.cap[m].V[2][n];
            double v3=E->sphere.cap[m].V[3][n], speed2=v1*v1+v2*v2+v3*v3;
            double t=E->T[m][n], eta=E->VI[E->mesh.levmax][m][n];
            double z=(E->sphere.ro-E->sx[m][3][n])*E->data.radius_km;
            if (!isfinite(speed2) || !isfinite(t) || !isfinite(eta) || eta<=0) invalid++;
            w85_st_candidate(peak+0,m,n,speed2);
            w85_st_candidate(peak+1,m,n,-t);
            w85_st_candidate(peak+2,m,n,t);
            w85_st_candidate(peak+3,m,n,-eta);
            w85_st_candidate(peak+4,m,n,eta);
            if (z>=200 && z<=2600) {
                w85_st_candidate(peak+5,m,n,speed2);
                w85_st_candidate(peak+6,m,n,-t);
                w85_st_candidate(peak+7,m,n,t);
            }
        }
    w85_st_push(NULL);
    w85_st_push(NULL);
    if (w85_st.depth) abort();
    w85_st.active=0;
    w85_st_sink=NULL;
    fprintf(f,"{\"step\":%d,\"rank\":%d,\"timers\":{",E->monitor.solution_cycles,E->parallel.me);
    for (i=0;i<w85_st.count;i++) {
        const struct w85_st_timer *timer=&w85_st.timer[i];
        fprintf(f,"%s\"%s\":{\"inclusive\":%.17g,\"exclusive\":%.17g,\"calls\":%d}",
                i?",":"",timer->name,timer->inclusive,timer->exclusive,timer->calls);
    }
    fprintf(f,"},\"invalid_nodes\":%d,\"extrema\":{",invalid);
    for (i=0;i<8;i++) {
        fprintf(f,"%s\"%s\":",i?",":"",names[i]);
        w85_st_write_node(E,peak[i]);
    }
    fputs("}}\n",f);
    if (fflush(f) || ferror(f)) {
        fprintf(stderr,"W85 Stokes log write failed on rank %d\n",E->parallel.me);
        MPI_Abort(E->parallel.world,73);
    }
}
#endif /* W85_STOKES_DRIVER */

#define w85_st_pop() w85_st_push(NULL)
#endif
