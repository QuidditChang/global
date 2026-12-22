/* Element subsampling, not additional physics. Only the transport and
 * velocity intervals are live calls. Isolated factor and phase timings
 * use a read-only replay on the same element, charged to micro_replay. */
#include "material_properties.h"
#define W85_TRACE_DRIVER
#include "w85_tracer.h"
#undef W85_TRACE_DRIVER
static struct w85_trace_metrics w85_particles;
static struct {
    long long elements,sampled;
    int offset;
    double transport,phase,kd,kT,kC,clock;
} w85_sample;
static FILE *w85_samples;

static void w85_sample_begin(struct All_variables *E)
{
    int j,period=E->lmesh.nel<127?E->lmesh.nel:127;
    double t;
    if(!pt_active)return;
    if(!w85_samples) {
        char path[1024];
        const char *dir=getenv("PICES_TIMING_DIR");
        snprintf(path,sizeof(path),"%s/sample_rank_%04d.jsonl",dir?dir:"timing",E->parallel.me);
        w85_samples=fopen(path,"w");
        if(!w85_samples)pices_fail(E,"cannot open element sampling stream");
    }
    memset(&w85_sample,0,sizeof(w85_sample));
    memset(&w85_particles,0,sizeof(w85_particles));
    w85_particles.push=pt_push;w85_particles.pop=pt_pop;
    w85_trace=&w85_particles;
    w85_sample.offset=(E->parallel.me+17*E->monitor.solution_cycles)%(period?period:1);
    for(j=0;j<64;j++){t=MPI_Wtime();w85_sample.clock+=MPI_Wtime()-t;}
    w85_sample.clock/=64;
}
static void w85_replay(struct All_variables *E,int e,const struct Shape_function_dA *omega,
    double rtf[4][9],const double *field,double *tg,int source)
{
    int g;
    volatile double sink=0.0;
    double t,depth,v=0;
    t=MPI_Wtime();
    depth=(1.-.5*(E->sx[1][3][E->ien[1][e].node[1]]+
                   E->sx[1][3][E->ien[1][e].node[5]]))*E->data.radius_km*1.e3;
    sink=conductivity_depth_factor(E,depth);
    w85_sample.kd+=MPI_Wtime()-t;
    t=MPI_Wtime();
    sink=conductivity_element_composition_factor(E,1,e);
    w85_sample.kC+=MPI_Wtime()-t;
    t=MPI_Wtime();
    for(g=1;g<=8;g++)v+=conductivity_temperature_factor(E,tg[g]);
    sink=v;
    w85_sample.kT+=MPI_Wtime()-t;
    if(E->pices.eba) {
        t=MPI_Wtime();v=0;
        for(g=1;g<=W70_NQ;g++){
            struct W70HeatPoint gp;
            w70_eval_heat(E,e,g,omega,rtf,field,&gp,source);
            v+=gp.capacity+gp.pressure;
        }
        sink=v;
        w85_sample.phase+=MPI_Wtime()-t;
    }
    (void)sink;
}
static inline void w85_transport(struct All_variables *E,int e,const struct Shape_function_dA *omega,
    double rtf[4][9],const double *field,double *tg,double *rho,double *cp,double *k,double *kap,int source)
{
    double start=0;
    int chosen=pt_active && (e-1)%127==w85_sample.offset;
    if(pt_active)w85_sample.elements++;
    if(chosen)start=MPI_Wtime();
    thermal_transport_at_gp(E,1,e,tg,E->control.reference_conductivity,rho,cp,k,kap);
    if(chosen) {
        w85_sample.transport+=MPI_Wtime()-start;
        w85_sample.sampled++;
        PT_CALL("micro_replay",w85_replay(E,e,omega,rtf,field,tg,source));
    }
}
static void w85_sample_end(struct All_variables *E)
{
    if(!pt_active)return;
    w85_trace=NULL;
    fprintf(w85_samples,"{\"step\":%d,\"rank\":%d,\"elements\":%lld,\"sampled\":%lld,"
        "\"k_s\":%.12g,\"phase_s\":%.12g,\"kd_s\":%.12g,\"kT_s\":%.12g,\"kC_s\":%.12g,"
        "\"velocity_s\":%.12g,\"velocity_samples\":%lld,\"velocity_calls\":%lld,\"clock_s\":%.12g}\n",
        E->monitor.solution_cycles,E->parallel.me,w85_sample.elements,w85_sample.sampled,
        w85_sample.transport,w85_sample.phase,w85_sample.kd,w85_sample.kT,w85_sample.kC,
        w85_particles.seconds,w85_particles.samples,w85_particles.calls,w85_sample.clock);
    fflush(w85_samples);
}
