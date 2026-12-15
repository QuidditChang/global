#ifndef W85_TRACER_H
#define W85_TRACER_H
/* Only attached while PICES advances particles.  No checkpoint state. */
struct w85_trace_metrics {
    void (*push)(const char *);
    void (*pop)(void);
    long long calls, samples;
    double seconds;
};
#ifdef W85_TRACE_DRIVER
struct w85_trace_metrics *w85_trace = NULL;
#elif defined(__GNUC__) || defined(__INTEL_COMPILER)
struct w85_trace_metrics *w85_trace __attribute__((weak)) = 0;
#else
extern struct w85_trace_metrics *w85_trace;
#endif
#endif
