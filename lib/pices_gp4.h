#ifndef CITCOMS_PICES_GP4_H
#define CITCOMS_PICES_GP4_H

/* The EBA PICES heat update and its Stokes loads must use the same rule.
 * Other formulations keep the original nodal phase loads. */
static inline int pices_gp4_active(const struct All_variables *E)
{
    return E->pices.enabled && E->pices.eba && E->control.eba_formulation;
}

const double *w70_force(struct All_variables *, int element, int phase);
const double *w70_background(struct All_variables *, int cap);
#endif
