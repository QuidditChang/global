/*
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 *
 *<LicenseText>
 *
 * CitcomS by Louis Moresi, Shijie Zhong, Lijie Han, Eh Tan,
 * Clint Conrad, Michael Gurnis, and Eun-seo Choi.
 * Copyright (C) 1994-2005, California Institute of Technology.
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 *
 *</LicenseText>
 *
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
/* Functions relating to the determination of viscosity field either
   as a function of the run, as an initial condition or as specified from
   a previous file */


#include <math.h>
#include <float.h>
#include <string.h>
#include <ctype.h>
#include <stdlib.h>
#include <sys/types.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "pices.h"
#include "w85_stokes.h"
#include "parsing.h"
#include "Steinberger_nuref.h"
#include "phase_change.h"


void myerror(struct All_variables *,char *);
void construct_id(struct All_variables*);
void velocity_apply_internal_bcs(struct All_variables*);
void regional_velocity_boundary_conditions(struct All_variables*);
//void find_trench_location(struct All_variables*);

static void apply_low_visc_wedge_channel(struct All_variables *E, float **evisc);
static void low_viscosity_channel_factor1(struct All_variables *E, float *F, float **evisc);
static void low_viscosity_channel_factor2(struct All_variables *E, float *F);
static void low_viscosity_wedge_factor(struct All_variables *E, float *F);
static void record_tracer_visc();
static void read_tracer_visc();
static void read_tracer_visc22();
static void get_shape_functions();
void parallel_process_termination();

/* Apply the equilibrium pPv fraction before stress dependence, yielding and
 * the final viscosity bounds. Recompute from the current temperature field. */
static void visc_from_pPv(struct All_variables *E, float **evisc)
{
    int cap, element, gp, a;
    const int ends = enodes[E->mesh.nsd];
    const int vpts = vpoints[E->mesh.nsd];

    if(!E->control.pPv_enabled || E->control.pPv_eta_ratio == 1.0)
        return;
    for(cap=1; cap<=E->sphere.caps_per_proc; cap++)
        for(element=1; element<=E->lmesh.nel; element++)
            for(gp=1; gp<=vpts; gp++) {
                double temperature = 0.0, fraction, viscosity;
                for(a=1; a<=ends; a++)
                    temperature += E->T[cap][E->ien[cap][element].node[a]]
                                 * E->N.vpt[GNVINDEX(a,gp)];
                fraction = pPv_fraction_at_gp(E, cap, element, gp, temperature);
                viscosity = evisc[cap][(element-1)*vpts+gp]
                          * pPv_viscosity_factor(E, fraction);
                if(!isfinite(viscosity) || viscosity <= 0.0 ||
                   viscosity > FLT_MAX || (float)viscosity == 0.0f)
                    myerror(E, "Invalid pPv viscosity before stress/plastic limits");
                evisc[cap][(element-1)*vpts+gp] = viscosity;
            }
}

/* Shared by the standalone parser and the Pyre property bridge. */
void validate_rheol7_settings(struct All_variables *E)
{
    int i;
    const int mode = E->viscosity.RHEOL;
    if(!steinberger_is_family(mode))
        return;
    if(!isfinite(E->viscosity.cold_scale) || E->viscosity.cold_scale < 0.0) {
        fprintf(stderr,"rheol=%d rank=%d: cold_scale must be finite and >= 0; got %.9g\n",
                mode,E->parallel.me,E->viscosity.cold_scale);
        fflush(stderr);
        MPI_Abort(E->parallel.world,8);
        exit(8);
    }
    if(!steinberger_validate_correction(mode,E->viscosity.rheol7_layer_factors,
        E->viscosity.rheol7_poly_a,E->viscosity.rheol7_poly_b,E->viscosity.rheol7_poly_c)) {
        fprintf(stderr,"rheol=%d rank=%d: correction coefficients must be finite "
                "and f(z)>0 throughout each depth segment [0,410,520,660,2891] km\n",
                mode,E->parallel.me);
        fflush(stderr);
        MPI_Abort(E->parallel.world,8);
        exit(8);
    }
    if(E->parallel.me == 0) {
        fprintf(stderr,"rheol=%d: TDEPV=%d cold_scale=%.9g hot_scale=1 "
                "rheol_family_v1 correction=%s temperature=nd filter410=mpi_center_v2\n",mode,
                E->viscosity.TDEPV,E->viscosity.cold_scale,
                mode==7 ? "baseline" : (mode==71 ? "layer_constant" : "layer_quadratic"));
        for(i=0;mode!=7 && i<STEINBERGER_LAYERS;i++) {
            if(mode==71)
                fprintf(stderr,"rheol71 segment=%d factor=%.17g\n",i,
                        E->viscosity.rheol7_layer_factors[i]);
            else
                fprintf(stderr,"rheol72 segment=%d a=%.17g b=%.17g c=%.17g\n",i,
                        E->viscosity.rheol7_poly_a[i],E->viscosity.rheol7_poly_b[i],
                        E->viscosity.rheol7_poly_c[i]);
        }
        fflush(stderr);
    }
}

static void rheol7_failure(struct All_variables *E, const char *reason,
                          int cap, int element, int gp, double depth,
                          double temperature_nd, double tref_K, double viscosity)
{
    int a, stream;
    FILE *fp;
    double tk = E->data.Ttop + E->data.ref_temperature*temperature_nd;
    double reference = steinberger_nuref_mode(E->viscosity.RHEOL,depth,tref_K,
        E->data.ref_viscosity,E->viscosity.rheol7_layer_factors,
        E->viscosity.rheol7_poly_a,E->viscosity.rheol7_poly_b,E->viscosity.rheol7_poly_c);
    double az = steinberger_Az(depth);
    double scale = tk < tref_K ? E->viscosity.cold_scale : 1.0;
    double logeta = reference > 0.0 ? log(reference) : NAN;
    const double lower = 0.0;
    const double upper = 1.0;
    if(E->viscosity.TDEPV)
        logeta += scale*az*(1.0/tk-1.0/tref_K);
    for(stream=0;stream<2;stream++) {
        fp = stream == 0 ? stderr : E->fp;
        if(!fp || (stream == 1 && fp == stderr)) continue;
        fprintf(fp,"rheol=%d fatal: %s; rank=%d step=%d cap=%d element=%d gp=%d\n"
                "depth_km=%.17g T_nd=%.17g T_K=%.17g Tref_K=%.17g "
                "refvisc=%.17g Az_K=%.17g cold_scale=%.9g side_scale=%.17g TDEPV=%d\n"
                "nuref=%.17g eta=%.17g ln_eta=%.17g FLT_MAX=%.9g "
                "VMIN=%d min=%.9g VMAX=%d max=%.9g (limits applied later)\n",
                E->viscosity.RHEOL,reason,E->parallel.me,E->monitor.solution_cycles,cap,element,gp,
                depth,temperature_nd,tk,tref_K,E->data.ref_viscosity,az,
                E->viscosity.cold_scale,scale,E->viscosity.TDEPV,
                reference,viscosity,logeta,(double)FLT_MAX,
                E->viscosity.MIN,E->viscosity.min_value,
                E->viscosity.MAX,E->viscosity.max_value);
        fprintf(fp,"rheol7_clip_diag_v1 rank=%d Ttop_K=%.17g Tbottom_K=%.17g "
                "DeltaT_K=%.17g toptbc=%d bottbc=%d toptbcval=%.17g bottbcval=%.17g\n"
                "clip_lower_nd=%.17g clip_upper_nd=%.17g clip_lower_K=%.17g "
                "clip_upper_K=%.17g\n"
                "clip_checks_failed: lower_nonfinite=%d upper_nonfinite=%d "
                "Ttop_nonfinite=%d DeltaT_nonfinite=%d DeltaT_nonpositive=%d "
                "bounds_unordered=%d lower_K_nonpositive=%d\n",
                E->parallel.me,E->data.Ttop,E->data.Tbottom,E->data.ref_temperature,
                E->mesh.toptbc,E->mesh.bottbc,E->control.TBCtopval,E->control.TBCbotval,
                lower,upper,E->data.Ttop+E->data.ref_temperature*lower,
                E->data.Ttop+E->data.ref_temperature*upper,
                !isfinite(lower),!isfinite(upper),!isfinite(E->data.Ttop),
                !isfinite(E->data.ref_temperature),E->data.ref_temperature<=0.0,
                lower>=upper,E->data.Ttop+E->data.ref_temperature*lower<=0.0);
        for(a=1;a<=enodes[E->mesh.nsd];a++) {
            int node = E->ien[cap][element].node[a];
            double raw = E->T[cap][node];
            double clipped = raw;
            double weight = E->N.vpt[GNVINDEX(a,gp)];
            if(isfinite(clipped)) {
                if(clipped < lower) clipped = lower;
                if(clipped > upper) clipped = upper;
            }
            fprintf(fp,"rank=%d node=%d T_nd=%.9g node_nonfinite=%d "
                    "clipped_T_nd=%.17g weight=%.17g weight_nonfinite=%d\n",
                    E->parallel.me,node,raw,!isfinite(raw),
                    clipped,weight,!isfinite(weight));
        }
        fflush(fp);
    }
    MPI_Abort(E->parallel.world,8);
    exit(8);
}

static double strict_rheology_reference_temperature(struct All_variables *E,
                                                     int cap, int element,
                                                     int gp)
{
    int a, node, radial_node;
    double temperature;
    const int ends = enodes[E->mesh.nsd];

    if(!E->refstate.has_temperature) {
        myerror(E, "Reference-state Tref is required for EBA rheology");
    }

    temperature = 0.0;
    for(a=1; a<=ends; a++) {
        node = E->ien[cap][element].node[a];
        radial_node = (node - 1) % E->lmesh.noz + 1;
        temperature += E->refstate.Tref[radial_node]
                     * E->N.vpt[GNVINDEX(a,gp)];
    }
    return temperature;
}


/* The legacy vector reader accepts partial lists and trailing junk. Keep the
 * four rheology coefficients exact and double precision in both input paths. */
static void read_rheol7_vector(struct All_variables *E, char *name, double *values)
{
    char text[2048], *position, *end;
    int i, valid = 1;
    if(!input_string(name,text,"",E->parallel.me)) return;
    position = text;
    for(i=0;i<STEINBERGER_LAYERS;i++) {
        while(isspace((unsigned char)*position)) position++;
        values[i] = strtod(position,&end);
        if(end==position || !isfinite(values[i])) { valid=0; break; }
        position = end;
        while(isspace((unsigned char)*position)) position++;
        if(i<STEINBERGER_LAYERS-1) {
            if(*position!=',') { valid=0; break; }
            position++;
        } else if(*position!='\0') valid=0;
    }
    if(!valid) {
        fprintf(stderr,"rheol=%d rank=%d: %s requires exactly four finite "
                "comma-separated numbers\n",E->viscosity.RHEOL,E->parallel.me,name);
        fflush(stderr);
        MPI_Abort(E->parallel.world,8);
        exit(8);
    }
}

void viscosity_system_input(struct All_variables *E)
{
    int m=E->parallel.me;
    int i;

    /* default values .... */
    for(i=0;i<40;i++) {
        E->viscosity.N0[i]=1.0;
        E->viscosity.T[i] = 0.0;
        E->viscosity.Z[i] = 0.0;
        E->viscosity.E[i] = 0.0;

	E->viscosity.pdepv_a[i] = 1.e20; /* \sigma_y = min(a + b * (1-r),y) */
	E->viscosity.pdepv_b[i] = 0.0;
	E->viscosity.pdepv_y[i] = 1.e20;


    }
    for(i=0;i<30;i++)
      E->viscosity.cdepv_ff[i] = 1.0; /* flavor factors for CDEPV */


    /* read in information */
    input_boolean("VISC_UPDATE",&(E->viscosity.update_allowed),"on",m);
    input_int("rheol",&(E->viscosity.RHEOL),"3",m);
    input_float("cold_scale",&(E->viscosity.cold_scale),"0.5",m);
    steinberger_defaults(E->viscosity.rheol7_layer_factors,E->viscosity.rheol7_poly_a,
                        E->viscosity.rheol7_poly_b,E->viscosity.rheol7_poly_c);
    if(E->viscosity.RHEOL==71)
        read_rheol7_vector(E,"rheol7_layer_factors",E->viscosity.rheol7_layer_factors);
    if(E->viscosity.RHEOL==72) {
        read_rheol7_vector(E,"rheol7_poly_a",E->viscosity.rheol7_poly_a);
        read_rheol7_vector(E,"rheol7_poly_b",E->viscosity.rheol7_poly_b);
        read_rheol7_vector(E,"rheol7_poly_c",E->viscosity.rheol7_poly_c);
    }
    input_int("num_mat",&(E->viscosity.num_mat),"1",m);
    input_float_vector("visc0",E->viscosity.num_mat,(E->viscosity.N0),m);

    input_boolean("TDEPV",&(E->viscosity.TDEPV),"on",m);
    validate_rheol7_settings(E);
    if (E->viscosity.TDEPV) {
        input_float_vector("viscT",E->viscosity.num_mat,(E->viscosity.T),m);
        input_float_vector("viscE",E->viscosity.num_mat,(E->viscosity.E),m);
        input_float_vector("viscZ",E->viscosity.num_mat,(E->viscosity.Z),m);
    }


    E->viscosity.sdepv_misfit = 1.0;
    input_boolean("SDEPV",&(E->viscosity.SDEPV),"off",m);
    if (E->viscosity.SDEPV) {
      E->viscosity.sdepv_visited = 0;
      input_float_vector("sdepv_expt",E->viscosity.num_mat,(E->viscosity.sdepv_expt),m);
    }


    input_boolean("PDEPV",&(E->viscosity.PDEPV),"off",m); /* plasticity addition by TWB */
    if (E->viscosity.PDEPV) {
      E->viscosity.pdepv_visited = 0;

      input_boolean("pdepv_eff",&(E->viscosity.pdepv_eff),"on",m);
      input_float_vector("pdepv_a",E->viscosity.num_mat,(E->viscosity.pdepv_a),m);
      input_float_vector("pdepv_b",E->viscosity.num_mat,(E->viscosity.pdepv_b),m);
      input_float_vector("pdepv_y",E->viscosity.num_mat,(E->viscosity.pdepv_y),m);

      input_float("pdepv_offset",&(E->viscosity.pdepv_offset),"0.0",m);
    }
    if(E->viscosity.PDEPV || E->viscosity.SDEPV)
      input_float("sdepv_misfit",&(E->viscosity.sdepv_misfit),"0.001",m);


    input_boolean("cdepv_element",&E->viscosity.cdepv_element,"off",m);
    input_double("ulvz_thickness_km",&E->viscosity.ulvz_thickness_km,"0",m);
    input_double("ulvz_visc_min",&E->viscosity.ulvz_visc_min,"0",m);
    input_boolean("CDEPV",&(E->viscosity.CDEPV),"off",m);
    if(E->viscosity.CDEPV){
      /* compositional viscosity */
      if(E->control.tracer < 1){
	fprintf(stderr,"error: CDEPV requires tracers, but tracer is off\n");
	parallel_process_termination();
      }
      if(E->trace.nflavors > 30)
	myerror(E,"error: too many flavors for CDEPV");
      /* The PG parser historically permits partial lists. PICES needs the
       * exact endmember vector, including background at index zero. */
      {
        char method[1024];
        input_string("energy_solver",method,"pg",m);
        if(!strcmp(method,"pices")) {
            char text[1024], *pos=text, *end;
            input_string("cdepv_ff",text,"",m);
            for(i=0;i<E->trace.nflavors;i++) {
                float f=strtof(pos,&end);
                if(pos==end || !isfinite(f) || !(f>0))
                    myerror(E,"PICES cdepv_ff needs finite positive factors");
                while(isspace((unsigned char)*end)) end++;
                if(*end != (i+1<E->trace.nflavors ? ',' : '\0'))
                    myerror(E,"PICES cdepv_ff needs exactly one factor per flavor");
                E->viscosity.cdepv_ff[i]=f;
                pos=end+1;
            }
        } else {
            input_float_vector("cdepv_ff",E->trace.nflavors,E->viscosity.cdepv_ff,m);
        }
      }
      for(i=0;i<E->trace.nflavors;i++) {
        if(!isfinite(E->viscosity.cdepv_ff[i]) || E->viscosity.cdepv_ff[i]<=0)
            myerror(E,"cdepv_ff factors must be positive and finite");
        E->viscosity.cdepv_ff[i]=log(E->viscosity.cdepv_ff[i]);
      }
    }


    input_boolean("low_visc_channel",&(E->viscosity.channel),"off",m);
    input_boolean("low_visc_wedge",&(E->viscosity.wedge),"off",m);

    input_float("lv_min_radius",&(E->viscosity.lv_min_radius),"0.9764",m);
    input_float("lv_max_radius",&(E->viscosity.lv_max_radius),"0.9921",m);
    input_float("lv_channel_thickness",&(E->viscosity.lv_channel_thickness),"0.0047",m);
    input_float("lv_reduction",&(E->viscosity.lv_reduction),"0.5",m);

    input_boolean("VMAX",&(E->viscosity.MAX),"off",m);
    if (E->viscosity.MAX)
        input_float("visc_max",&(E->viscosity.max_value),"1e22,1,nomax",m);

    input_boolean("VMIN",&(E->viscosity.MIN),"off",m);
    if (E->viscosity.MIN)
        input_float("visc_min",&(E->viscosity.min_value),"1e20",m);

    return;

}


void viscosity_input(struct All_variables *E)
{
    int m = E->parallel.me;

    input_string("Viscosity",E->viscosity.STRUCTURE,"system",m);
    input_int ("visc_smooth_method",&(E->viscosity.smooth_cycles),"0",m);

    if ( strcmp(E->viscosity.STRUCTURE,"system") == 0)
        E->viscosity.FROM_SYSTEM = 1;
    else
        E->viscosity.FROM_SYSTEM = 0;

    if (E->viscosity.FROM_SYSTEM)
        viscosity_system_input(E);

    return;
}



/* Ratio composition stores flavor f at f-1. TWW/MASS use float weights,
 * so a pure endmember projected to nodes can exceed one by a few ulps. */
static double pices_rheology_fraction(struct All_variables *E, double c)
{
    if(!isfinite(c) || c < -1.e-5 || c > 1.0+1.e-5)
        myerror(E,"Invalid PICES fraction in compositional viscosity");
    return c < 0.0 ? 0.0 : (c > 1.0 ? 1.0 : c);
}

/* PICES validation restricts non-unit CDEPV factors to C21 and C24.
 * As in visc_from_C, cdepv_ff holds log(f). Q1 interpolation commutes
 * with the weighted sum of logs, but not with exp or the viscosity cutoffs.
 * No geological overrides, age fields or previous viscosity are needed. */
static void visc_from_pices_C(struct All_variables *E, float **evisc)
{
    const double l21 = E->viscosity.cdepv_ff[21], l24 = E->viscosity.cdepv_ff[24];
    const int elemental = E->viscosity.cdepv_element;
    const int ends = enodes[E->mesh.nsd], vpts = vpoints[E->mesh.nsd];
    int m, e, a, gp;

    if(l21 == 0.0 && l24 == 0.0) return;
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        double **fraction = elemental ? E->composition.comp_el[m] : E->composition.comp_node[m];
        for(e=1; e<=E->lmesh.nel; e++) {
            double log_factor[9], factor = 1.0;
            int active = 0;
            for(a=1; a<=(elemental ? 1 : ends); a++) {
                int id = elemental ? e : E->ien[m][e].node[a];
                double c21 = pices_rheology_fraction(E,fraction[20][id]);
                double c24 = pices_rheology_fraction(E,fraction[23][id]);
                if(c21+c24 > 1.0+1.e-5)
                    myerror(E,"C21+C24 exceeds unity in PICES viscosity");
                log_factor[a] = c21*l21 + c24*l24;
                if(log_factor[a] != 0.0) active = 1;
            }
            if(!active) continue;
            if(elemental) factor = exp(log_factor[1]);
            for(gp=1; gp<=vpts; gp++) {
                int id = (e-1)*vpts+gp;
                double eta;
                if(!elemental) {
                    double log_gp = 0.0;
                    for(a=1; a<=ends; a++)
                        log_gp += E->N.vpt[GNVINDEX(a,gp)] * log_factor[a];
                    factor = exp(log_gp);
                }
                eta = evisc[m][id] * factor;
                if(!isfinite(eta) || eta <= 0.0 || eta > FLT_MAX || (float)eta == 0.0f)
                    myerror(E,"Invalid PICES compositional viscosity before limits");
                evisc[m][id] = (float)eta;
            }
        }
    }
}

/* Always use the local element fraction for the cutoff. A weak neighbor
 * alone must not unlock the lower bound in a cell with no C21. */
static float pices_viscosity_floor(struct All_variables *E, int m, int e)
{
    double c = pices_rheology_fraction(E,E->composition.comp_el[m][20][e]);
    double host = E->viscosity.min_value, ulvz = E->viscosity.ulvz_visc_min;
    if(c == 0.0) return E->viscosity.min_value;
    if(c == 1.0) return (float)ulvz;
    return (float)exp((1.0-c)*log(host) + c*log(ulvz));
}

/* Same material mask for all stages and both CDEPV samplers. Weight each
 * cell by its volume times C21 and its velocity quadrature points equally.
 * Count points at VMIN immediately after applying limits, before smoothing. */
enum { UV_RAW, UV_COMP, UV_LIMITED, UV_FILTERED, UV_HITS, UV_VOLUME, UV_COUNT };
static void ulvz_viscosity_sample(struct All_variables *E, float **eta,
                                  double *local, int stage)
{
    const int vpts = vpoints[E->mesh.nsd];
    int m,e,g;
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(e=1; e<=E->lmesh.nel; e++) {
            double c = E->composition.comp_el[m][20][e], weight;
            float lower = 0.0f;
            if(c <= 0.0) continue;
            weight = c * E->eco[m][e].area / vpts;
            if(stage == UV_RAW) local[UV_VOLUME] += weight*vpts;
            if(stage == UV_LIMITED && E->viscosity.MIN)
                lower = E->viscosity.ulvz_visc_min > 0.0 ?
                        pices_viscosity_floor(E,m,e) : E->viscosity.min_value;
            for(g=1; g<=vpts; g++) {
                float value = eta[m][(e-1)*vpts+g];
                local[stage] += weight * value;
                if(lower > 0.0f && value == lower) local[UV_HITS] += weight;
            }
        }
    if(stage == UV_FILTERED) {
        double total[UV_COUNT];
        MPI_Reduce(local,total,UV_COUNT,MPI_DOUBLE,MPI_SUM,0,E->parallel.world);
        if(E->parallel.me == 0 && E->fp) {
            double volume = total[UV_VOLUME], inv = volume > 0.0 ? 1.0/volume : 0.0;
            double scale = E->data.ref_viscosity * inv;
            fprintf(E->fp,"PICES_ULVZ_VISCOSITY step=%d sampler=%s c21_volume_nd=%.17g"
                    " valid=%d eta_raw_Pa_s=%.17g eta_composition_Pa_s=%.17g"
                    " eta_limited_Pa_s=%.17g eta_filtered_Pa_s=%.17g floor_fraction=%.17g\n",
                    E->monitor.solution_cycles,E->viscosity.cdepv_element ? "element" : "node",
                    volume,volume>0.0,total[UV_RAW]*scale,total[UV_COMP]*scale,
                    total[UV_LIMITED]*scale,total[UV_FILTERED]*scale,total[UV_HITS]*inv);
        }
    }
}

void get_system_viscosity(E,propogate,evisc,visc)
     struct All_variables *E;
     int propogate;
     float **evisc,**visc;
{
    void find_trench_location();    

    void visc_from_mat();
    void visc_from_T();
    void visc_from_S();

    void visc_from_P();
    void visc_from_C();
    void visc_from_C2();

    void visc_from_PB();

    void viscosity_filter();

    void apply_viscosity_smoother();
    void visc_from_gint_to_nodes();
    void visc_from_nodes_to_gint();
    void weak_plate_boundary_from_velocities();
    void weak_plate_boundary_from_velocities_v2();
    void weak_slab_hinge_wedge();
    void apply_smooth_viscbc();
    //void velocity_apply_internal_bcs();



    int i,j,m;
    float temp1,temp2,*vvvis;
    float rad;
    double *TG;

    const int vpts = vpoints[E->mesh.nsd];
    static int last_ulvz_step = -1;
    double ulvz_metrics[UV_COUNT] = {0};
    const int sample = E->pices.enabled && E->viscosity.CDEPV &&
        E->viscosity.ulvz_thickness_km > 0.0 &&
        last_ulvz_step != E->monitor.solution_cycles && pices_ulvz_sample_step(E);

    /*if (E->control.lith_age_time) {
	find_trench_location(E);
    }*/

    w85_st_push("viscosity");
    w85_st_push("viscosity_temperature");
    if(E->viscosity.TDEPV || steinberger_is_family(E->viscosity.RHEOL))
        visc_from_T(E,evisc,propogate);
    else
        visc_from_mat(E,evisc);
    w85_st_pop();

    if(E->viscosity.CDEPV && (E->pices.enabled || E->monitor.solution_cycles > 5)) {
      w85_st_push("viscosity_composition");
      if(sample) ulvz_viscosity_sample(E,evisc,ulvz_metrics,UV_RAW);
      if(E->pices.enabled)
          visc_from_pices_C(E,evisc);
      else
          visc_from_C(E,evisc,E->oldEVI[E->mesh.levmax]);
      if(sample) ulvz_viscosity_sample(E,evisc,ulvz_metrics,UV_COMP);
      w85_st_pop();
    }

    w85_st_push("viscosity_pPv");
    visc_from_pPv(E,evisc);
    w85_st_pop();

    if(E->viscosity.SDEPV)
      visc_from_S(E,evisc,propogate);

    /*if(E->control.tracer && E->monitor.solution_cycles > 0) 
      read_tracer_visc(E,evisc);*/

    if(E->viscosity.PDEPV && E->monitor.solution_cycles > 20)	/* "plasticity" */
      visc_from_P(E,evisc,E->oldEVI[E->mesh.levmax]);

/*    if(E->control.tracer)
       record_tracer_visc(E,E->oldEVI[E->mesh.levmax]); */

    /* Lijun add plate boundary features*/
    w85_st_push("viscosity_trench");
    visc_from_PB(E,evisc,propogate);
    w85_st_pop();

    //if(E->monitor.solution_cycles < 4000) {
        //weak_slab_hinge_wedge(E,evisc);
	//weak_plate_boundary_from_velocities_v2(E,evisc);
    //}

    if((E->viscosity.channel || E->viscosity.wedge) && E->monitor.solution_cycles > 10)
        apply_low_visc_wedge_channel(E, evisc);

    /*if(E->mesh.topvbc == 1) {
       apply_smooth_viscbc(E,evisc);
    }*/

    w85_st_push("viscosity_limits");
    /* min/max cut-off */
    if(E->viscosity.MAX) {
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=E->lmesh.nel;i++) {
		rad = 0.5*(E->sx[m][3][E->ien[m][i].node[1]]+E->sx[m][3][E->ien[m][i].node[8]]);
                for(j=1;j<=vpts;j++)
		    if(rad>0.89641) {
                        if(evisc[m][(i-1)*vpts + j] > E->viscosity.max_value)
                            evisc[m][(i-1)*vpts + j] = E->viscosity.max_value;
		    }
		    else {
                        if(evisc[m][(i-1)*vpts + j] > 5*E->viscosity.max_value)
                            evisc[m][(i-1)*vpts + j] = 5*E->viscosity.max_value;
		    }
	    }
    }

    if(E->viscosity.MIN) {
        const int local_floor = E->pices.enabled && E->viscosity.ulvz_visc_min > 0.0;
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=E->lmesh.nel;i++) {
                float lower = local_floor ? pices_viscosity_floor(E,m,i) : E->viscosity.min_value;
                for(j=1;j<=vpts;j++)
                    if(evisc[m][(i-1)*vpts + j] < lower)
                        evisc[m][(i-1)*vpts + j] = lower;
            }
    }

    if(sample) ulvz_viscosity_sample(E,evisc,ulvz_metrics,UV_LIMITED);
    w85_st_pop();
    //if(E->viscosity.CDEPV && E->monitor.solution_cycles > 5)    /* compositional prefactor */
      //visc_from_C2(E,evisc,E->oldEVI[E->mesh.levmax]);

    if (E->control.verbose)  {
      fprintf(E->fp_out,"output_evisc \n");
      for(m=1;m<=E->sphere.caps_per_proc;m++) {
        fprintf(E->fp_out,"output_evisc for cap %d\n",E->sphere.capid[m]);
      for(i=1;i<=E->lmesh.nel;i++)
          fprintf(E->fp_out,"%d %d %f %f\n",i,E->mat[m][i],evisc[m][(i-1)*vpts+1],evisc[m][(i-1)*vpts+7]);
      }
      fflush(E->fp_out);
    }

    /* interpolate from gauss quadrature points to node points for output, i.e., viscosity filtering */
    for(i=1;i<=2;i++) {
       w85_st_push("viscosity_interpolation");
       visc_from_gint_to_nodes(E,evisc,visc,E->mesh.levmax);
       visc_from_nodes_to_gint(E,visc,evisc,E->mesh.levmax);
       w85_st_pop();
       /* viscosity filtering */
       w85_st_push("viscosity_filter410");
       viscosity_filter(E,evisc);
       w85_st_pop();
    }

    if(sample) {
        ulvz_viscosity_sample(E,evisc,ulvz_metrics,UV_FILTERED);
        last_ulvz_step = E->monitor.solution_cycles;
    }
    /* update internal VBC */
    if(E->monitor.solution_cycles>0 && E->mesh.topvbc>=3) {
       regional_velocity_boundary_conditions(E);
       construct_id(E);
    }

    w85_st_pop();
    return;
}



void initial_viscosity(struct All_variables *E)
{
    if (E->viscosity.FROM_SYSTEM)
        get_system_viscosity(E,1,E->EVI[E->mesh.levmax],E->VI[E->mesh.levmax]);

    return;
}


void visc_from_mat(E,EEta)
     struct All_variables *E;
     float **EEta;
{

    int i,m,jj;

    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(i=1;i<=E->lmesh.nel;i++)
            for(jj=1;jj<=vpoints[E->mesh.nsd];jj++)
                EEta[m][ (i-1)*vpoints[E->mesh.nsd]+jj ]=E->viscosity.N0[E->mat[m][i]-1];

    return;
}


void visc_from_T(E,EEta,propogate)
     struct All_variables *E;
     float **EEta;
     int propogate;
{
    int m,i,j,k,l,z,p,jj,kk,imark,iii,jjj,kkk,intage,node,nodeg,nnn,ttt,count,bd_i,bd_j,bd_k;
    int theta_start,fi_start,rheo_trick,cap,flag,flag1,flag2,*PB3[4],cut_ocean_plate;
    float zero,e_6,one,eta0,Tave,depth,temp,tempa,temp1,temp2,TT[9],lon_inc,lon_inc1,lon_dcr;
    float zzz,zz[9],lon_temp,r_temp,r_min,lon_max,guide_dep,dip,dist1,d_wdg;
    float visc1, visc2, tempa_exp,*PB1[4],*PB2[4];
    float phi, theta, rad, fi, r, fi_trench, the_trench,v_trench;
    float find_age_in_MY();
    float T_max, T_min,age,age1,age2,viscE,viscT;
    char input_s[1000],pb_1[255],pb_2[255],bounds[255];
    double Tmaxd();
    double slope;
    const int vpts = vpoints[E->mesh.nsd];
    const int ends = enodes[E->mesh.nsd];
    const int nel = E->lmesh.nel;
    const int dims=E->mesh.nsd;
    const int oc=1,obc=2,ol=3,opl=4,oecl=5,weakarc=6,cuc=7,clc=8,cul=9,cml=10,cll=11,cratuc=12,cratlc=13,cratul=14,cratml=15,cratll=16,cecl=17,chem=18;
    FILE *fp,*fp1,*fp2,*fp3,*fp4;

    //void weak_plate_boundary_from_velocities();

    e_6 = 1.e-6;
    one = 1.0;
    zero = 0.0;
    imark = 0;

    switch (E->viscosity.RHEOL)   {
    case 7:  /* Fig.1/EBA baseline, without an empirical depth correction. */
    case 71: /* Positive layer multipliers. */
    case 72: /* Layer quadratics; defaults preserve the historical M2-A. */
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)
                for(jj=1;jj<=vpts;jj++) {
                    double depth_km = 0.0;
                    double tref_nd, temperature_nd = 0.0, viscosity;
                    for(kk=1;kk<=ends;kk++) {
                        double nodal_temperature = E->T[m][E->ien[m][i].node[kk]];
                        /* Match rheol=3: bound the nondimensional rheology input. */
                        if(isfinite(nodal_temperature)) {
                            if(nodal_temperature < 0.0) nodal_temperature = 0.0;
                            if(nodal_temperature > 1.0) nodal_temperature = 1.0;
                        }
                        depth_km += (1.0-E->sx[m][3][E->ien[m][i].node[kk]])
                                  * E->data.radius_km * E->N.vpt[GNVINDEX(kk,jj)];
                        temperature_nd += nodal_temperature
                                        * E->N.vpt[GNVINDEX(kk,jj)];
                    }
                    if(!E->refstate.has_temperature)
                        rheol7_failure(E,"missing reference-state Tref",m,i,jj,
                                       depth_km,temperature_nd,NAN,NAN);
                    tref_nd = strict_rheology_reference_temperature(E,m,i,jj);
                    if(E->viscosity.TDEPV && !isfinite(temperature_nd))
                        rheol7_failure(E,"nonfinite rheology temperature: inspect clipping checks, nodes and weights",
                                       m,i,jj,depth_km,temperature_nd,
                                       E->data.Ttop + E->data.ref_temperature*tref_nd,NAN);
                    viscosity = steinberger_viscosity_mode_nd(E->viscosity.RHEOL,depth_km,
                        tref_nd,temperature_nd,E->data.Ttop,E->data.ref_temperature,
                        E->data.ref_viscosity,E->viscosity.cold_scale,E->viscosity.TDEPV,
                        E->viscosity.rheol7_layer_factors,E->viscosity.rheol7_poly_a,
                        E->viscosity.rheol7_poly_b,E->viscosity.rheol7_poly_c);
                    if(!isfinite(viscosity) || viscosity <= 0. || viscosity > FLT_MAX ||
                       (float)viscosity == 0.0f)
                        rheol7_failure(E,"invalid temperature or viscosity outside float range",
                                       m,i,jj,depth_km,temperature_nd,
                                       E->data.Ttop + E->data.ref_temperature*tref_nd,viscosity);
                    EEta[m][(i-1)*vpts+jj] = viscosity;
                }
        break;

    case 1:                     /* eta = N_0 exp( E * (T_0 - T))  */
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];

                if(E->control.mat_control==0)
                    tempa = E->viscosity.N0[l-1];
                else if(E->control.mat_control==1)
                    tempa = E->viscosity.N0[l-1]*E->VIP[m][i];

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        temp += TT[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }

                    EEta[m][ (i-1)*vpts + jj ] = tempa*
                        exp( E->viscosity.E[l-1] * (E->viscosity.T[l-1] - temp));

                }
            }
        break;

    case 2:                     /* eta = N_0 exp(-T/T_0) */
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];

                if(E->control.mat_control==0)
                    tempa = E->viscosity.N0[l-1];
                else if(E->control.mat_control==1)
                    tempa = E->viscosity.N0[l-1]*E->VIP[m][i];

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        temp += TT[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }

                    EEta[m][ (i-1)*vpts + jj ] = tempa*
                        exp( -temp / E->viscosity.T[l-1]);

                }
            }
        break;

    case 3:                     /* eta = N_0 exp(E/(T+T_0) - E/(1+T_0)) */
        fp=fopen("filter_limit","r");
        if(!fp) {
              T_max=Tmaxd(E,E->T);
              T_min=Tmind(E,E->T);
              fp=fopen("filter_limit","w");
              fprintf(fp,"%f %f\n",T_max,T_min);
              fclose(fp);
        }
        else {
              fgets(input_s,1000,fp);
              sscanf(input_s,"%f %f",&T_max,&T_min);
              fclose(fp);
        }
        //one = 1.0;
        slope = ((1.0 - E->control.lith_age_mantle_temp) - E->control.lith_age_mantle_temp) / \
            (1.0 - E->control.lith_age_depth - (E->sphere.ri+2.0*E->control.lith_age_depth)); 

        T_max = 1.0; T_min = 0.0;

        for(m=1;m<=E->sphere.caps_per_proc;m++)
          for(kkk=1;kkk<=E->lmesh.noy;kkk++)
            for(jjj=1;jjj<=E->lmesh.nox;jjj++){

                for(iii=E->lmesh.noz;iii>=1;iii--)  {
                    if(kkk == 1)
                         bd_k = 1;
                    else
                         bd_k = 2;
                    if(jjj == 1)
                         bd_j = 1;
                    else
                         bd_j = 2;
                    if(iii == 1)
                         bd_i = 0;
                    else
                         bd_i = 1;

                    i = (iii-bd_i) + (jjj-bd_j)*(E->lmesh.noz-1)
                                + (kkk-bd_k)*(E->lmesh.noz-1)*(E->lmesh.nox-1);

                    node = iii + (jjj-1)*E->lmesh.noz
                             + (kkk-1)*E->lmesh.noz*E->lmesh.nox;

                    nodeg=E->lmesh.nxs-1+jjj+(E->lmesh.nys+kkk-2)*E->mesh.nox;

                    theta = E->sx[m][1][node];
                    phi = E->sx[m][2][node];
                    r = E->sx[m][3][node];

                    l = E->mat[m][i];
                    //tempa = E->viscosity.N0[l-1];//
                    /*if(r<0.6075969 && r>=0.55){
                        tempa = 100 - (100-0.1)*(cos((r-0.55)/(0.6075969-0.55)*3.14159)+1)/2;
                        viscE = E->viscosity.E[l-1];
                        viscT = E->viscosity.T[l-1];
                        }
                    else if(r<0.874431 && r>=0.6075969) {
                        tempa = 10 + (100-10)*(cos((r-0.6075969)/(0.874431-0.6075969)*3.14159)+1)/2;
                        viscE = E->viscosity.E[l-1];
                        viscT = E->viscosity.T[l-1];
                    }
                    else if(r<0.89640558 && r>=0.874431) {
                        tempa = 1 + (10-1)*45.5071428*(0.89640558-r);
                        viscE = E->viscosity.E[l-1];
                        viscT = E->viscosity.T[l-1];
                    }*/


                     
                   /* if(r<0.6075969 && r>=0.55){
                        tempa = 100- (100-0.1)*(cos((r-0.55)/(0.6075969-0.55)*3.14159)+1)/2;
		        viscE = E->viscosity.E[l-1];
		        viscT = E->viscosity.T[l-1];
                        }*/
                    /*else if(r<0.95 && r>=0.92) {
                        tempa = E->viscosity.N0[1] + (E->viscosity.N0[2]-E->viscosity.N0[1])*(cos((r-0.92)/0.03*3.14159)+1)/2;
                        viscE = E->viscosity.E[1] + (E->viscosity.E[2]-E->viscosity.E[1])*(cos((r-0.92)/0.03*3.14159)+1)/2;
                        viscT = E->viscosity.T[1] + (E->viscosity.T[2]-E->viscosity.T[1])*(cos((r-0.92)/0.03*3.14159)+1)/2;
                    }
                    else if(r<0.91 && r>0.85) {
                        tempa = E->viscosity.N0[2] + (E->viscosity.N0[3]-E->viscosity.N0[2])*(cos((r-0.85)/0.06*3.14159)+1)/2;
                        viscE = E->viscosity.E[2] + (E->viscosity.E[3]-E->viscosity.E[2])*(cos((r-0.85)/0.06*3.14159)+1)/2;
                        viscT = E->viscosity.T[2] + (E->viscosity.T[3]-E->viscosity.T[2])*(cos((r-0.85)/0.06*3.14159)+1)/2;
                    }
		    else if(r<=0.85 && r>0.80) {
                        tempa = E->viscosity.N0[3] + (100.0-E->viscosity.N0[3])*(cos((r-0.80)/0.05*3.14159)+1)/2;
                        viscE = E->viscosity.E[3] + (E->viscosity.E[3]-E->viscosity.E[3])*(cos((r-0.80)/0.05*3.14159)+1)/2;
                        viscT = E->viscosity.T[3] + (E->viscosity.T[3]-E->viscosity.T[3])*(cos((r-0.80)/0.05*3.14159)+1)/2;
                    }
                    else if(r<=0.80 && r>0.70) {
                        tempa = 100.0+ (E->viscosity.N0[3]-100.0)*(cos((r-0.70)/0.10*3.14159)+1)/2;
                        viscE = E->viscosity.E[3] + (E->viscosity.E[3]-E->viscosity.E[3])*(cos((r-0.60)/0.05*3.14159)+1)/2;
                        viscT = E->viscosity.T[3] + (E->viscosity.T[3]-E->viscosity.T[3])*(cos((r-0.60)/0.05*3.14159)+1)/2;
                    }*/
                   // else {
                        tempa = E->viscosity.N0[l-1];
                        viscE = E->viscosity.E[l-1];
                        viscT = E->viscosity.T[l-1];
                     //    }
		    /* superplasticity layer */
		    /*if(r<0.895 && r>=0.88) {
		         tempa = tempa * 0.01;
		         viscE = viscE/3.0;
		    }*/
		    /*if(fabs(E->flag_depth2[nodeg])<0.5 && r>0.978)
			viscE = 1.0 + (viscE-1.0)*fabs(E->flag_depth2[nodeg])/0.5;*/

                    j = 0;


                    /*if(E->control.tracer && E->trace.ntracer_flavor[m][0][i] == 0.0) {
                        E->T[m][node] = 0.0;
                    }*/

		    /* Jiashun add, remove overshoot and undershoot */
		    /*if(E->T[m][node]>=1.1*E->control.lith_age_mantle_temp) {
                         E->T[m][node] = 1.1*E->control.lith_age_mantle_temp;
                    }

		    if(E->T[m][node]<=-0.01) {
                         E->T[m][node] = -0.01;
                    }*/


                    for(kk=1;kk<=ends;kk++) {
                        TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                        zz[kk] = (1.-E->sx[m][3][E->ien[m][i].node[kk]]);
                    }

                    for(jj=1;jj<=vpts;jj++) {

                        temp=0.0;
                        zzz=0.0;
                        for(kk=1;kk<=ends;kk++)   {
                            TT[kk]=max(TT[kk],zero);
                            temp += min(TT[kk],T_max) * E->N.vpt[GNVINDEX(kk,jj)];
                            zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                        }

                        if(E->control.ala_pressure_buoyancy ||
                           E->control.eba_formulation)
                            one = strict_rheology_reference_temperature(E,m,i,jj);
                        else
                            one = E->control.lith_age_mantle_temp
                                + slope * (zzz - E->control.lith_age_depth);

                        if(E->control.mat_control==0) {
			   /*if(r>0.97 && fabs(E->flag_depth2[nodeg])*1000.0>200) { // && E->age_t[nodeg]>380.0/E->data.scalet) {
				temp1=10;
				if(r<0.98)
				    temp1=tempa+(temp1-tempa)*cos((0.98-r)/0.02*3.1415926);
				tempa=temp1;
			   }*/

			   if(temp < one)  /* enhance the weak viscosity of plume */
			      // if(r<0.896)
                                EEta[m][ (i-1)*vpts + jj ] = tempa*exp(2.8/(temp+viscT) - 2.8/(one+viscT) );
                           
			      // else
                              //     EEta[m][ (i-1)*vpts + jj ] = tempa*exp(viscE/(temp+viscT) - viscE/(one+viscT) );
			  // }
			   else
                               EEta[m][ (i-1)*vpts + jj ] = tempa*exp(viscE/(temp+viscT) - viscE/(one+viscT) );

                           /*temp1 = 25.0; flag=1.0;
                           if(EEta[m][(i-1)*vpts+jj]>temp1 && flag && r>0.92 && r<1.1 && fabs(E->flag_depth2[nodeg])*1000.0/6371.0<0.1)
                              if(fabs(E->flag_depth2[nodeg])*1000.0/6371.0<0.1){
                                  if(E->flag_depth2[nodeg]>0.0)
				      temp1 = 25.0+75.0*cos((fabs(E->flag_depth2[nodeg])*1000.0/6371.0-0.1)/0.1*3.1415926/2.0);
                                  EEta[m][(i-1)*vpts+jj]= temp1;
                              }*/
                            

                        }

                        if(E->control.mat_control==1) {
                                EEta[m][ (i-1)*vpts + jj ] = tempa*E->VIP[m][i]*exp( E->viscosity.E[l-1]/((temp-T_min)/(one-T_min)*one+E->viscosity.T[l-1]) - E->viscosity.E[l-1]/(one +E->viscosity.T[l-1]) );
                        }
 
                        /*fprintf(E->fp,"cycle=%d, iii=%d, rad=%f, e=%d, node=%d, EEta[%d]=%f\n",E->monitor.solution_cycles,iii,r,i,node,jj,EEta[m][(i-1)*vpts+jj]);
                        fflush(E->fp); */

                    } /* end of jj loop */
          
             }

      }
     break;


    case 4:

        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];
                if(E->control.mat_control) /* moved this up here TWB */
                  tempa = E->viscosity.N0[l-1] * E->VIP[m][i];
                else
                  tempa = E->viscosity.N0[l-1];

                j = 0;

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                    zz[kk] = (1.-E->sx[m][3][E->ien[m][i].node[kk]]);
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    zzz=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        TT[kk]=max(TT[kk],zero);
                        temp += min(TT[kk],one) * E->N.vpt[GNVINDEX(kk,jj)];
                        zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }


                    EEta[m][ (i-1)*vpts + jj ] = tempa*
                      exp( (E->viscosity.E[l-1] +  E->viscosity.Z[l-1]*zzz )
                           / (E->viscosity.T[l-1]+temp) );

                }
            }
        break;

    }

    return;
}



/* Fixed-geometry caps shared by the legacy rheol=3 and Vis7. The signed
 * distance is in units of 1000 km. Return an upper bound, never a floor.
 * Preserve the historical single-precision offsets and angular constant. */
static float trench_viscosity_cap(float r, float flag)
{
    float d1,d2,cap=FLT_MAX;
    if(r<0.97) return cap;
    d1=-flag*1000.0/6371.0+0.03f/2.0;
    d2=-flag*1000.0/6371.0-2.5*(1.0-r);
    if(fabs(d1)<=0.03f && d2<=0.0)
        cap=1.0+99.0*(1.0-cos(fabs(d1)/0.03f*3.1415926/2.0));
    if(fabs(d2)<=2*0.015f) {
        float tilted=1.0+99.0*(1.0-cos(pow(fabs(d2)/(2*0.015f),3.0)*3.1415926/2.0));
        if(tilted<cap) cap=tilted;
    }
    return cap;
}

/* Full-sphere action 2 supplies the time-dependent trench geometry. Use
 * the same +x,+y,+r corner as the regular case-3 node traversal, once per
 * element. Do not visit a partition's first cell twice at its low edges. */
static void vis7_trench_weakening(struct All_variables *E, float **eta)
{
    const int nx=E->lmesh.elx, ny=E->lmesh.ely, nz=E->lmesh.elz;
    const int vpts=vpoints[E->mesh.nsd];
    int m,x,y,z,g;
    if(!E->control.lith_age || !E->control.lith_age_time) return;
    if(!E->flag_depth2) {
        myerror(E,"Vis7 requires loaded time-dependent trench distances");
        return;
    }
    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(y=1;y<=ny;y++) for(x=1;x<=nx;x++) {
            int nodeg=E->lmesh.nxs+x+(E->lmesh.nys+y-1)*E->mesh.nox;
            float flag=E->flag_depth2[nodeg];
            if(!isfinite(flag)) {
                myerror(E,"Nonfinite Vis7 trench distance");
                return;
            }
            for(z=nz;z>0;z--) {
                int el=((y-1)*nx+x-1)*nz+z;
                float r=E->sx[m][3][E->ien[m][el].node[7]];
                float cap;
                if(r<0.97) break;
                cap=trench_viscosity_cap(r,flag);
                if(cap==FLT_MAX) continue;
                for(g=1;g<=vpts;g++) {
                    float *v=&eta[m][(el-1)*vpts+g];
                    if(*v>cap) *v=cap;
                }
            }
        }
}


void visc_from_PB(E,EEta,propogate)
	struct All_variables *E;
     float **EEta;
     int propogate;
{
    int m,i,j,k,l,z,jj,kk,imark,iii,jjj,kkk,intage,node,nodeg,nnn,ttt,count,bd_i,bd_j,bd_k;
    int theta_start,fi_start,rheo_trick,cap,flag,flag1,flag2,*PB3[4],cut_ocean_plate;
    int ie,el,lv,start_lev,start_node,node_coarse,node_fine;
    float zero,e_6,one,eta0,Tave,depth,temp,tempa,temp1,temp2,temp3,TT[9],lon_inc,lon_inc1,lon_dcr;
    float zzz,zz[9],lon_temp,r_temp,r_min,lon_max,guide_dep,dip,dist1,dist2,dist_max,d_wdg;
    float visc1, visc2, tempa_exp,*PB1[4],*PB2[4];
    float phi, theta, rad, fi, r, fi_trench, the_trench, v_trench;
    float find_age_in_MY();
    float T_max, T_min,age,age1,age2,viscE,viscT;
    char input_s[1000],pb_1[255],pb_2[255],bounds[255];
    double Tmaxd();
    const int vpts = vpoints[E->mesh.nsd];
    const int ends = enodes[E->mesh.nsd];
    const int nel = E->lmesh.nel;
    const int dims=E->mesh.nsd;
    FILE *fp,*fp1,*fp2,*fp3,*fp4;

    //void weak_plate_boundary_from_velocities();

    e_6 = 1.e-6;
    one = 1.0;
    zero = 0.0;
    imark = 0;

    switch (E->viscosity.RHEOL)   {
    case 7:
        vis7_trench_weakening(E,EEta);
        break;

    case 1:			/* eta = N_0 exp( E * (T_0 - T))  */
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];

                if(E->control.mat_control==0)
                    tempa = E->viscosity.N0[l-1];
                else if(E->control.mat_control==1)
                    tempa = E->viscosity.N0[l-1]*E->VIP[m][i];

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        temp += TT[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }

                    EEta[m][ (i-1)*vpts + jj ] = tempa*
                        exp( E->viscosity.E[l-1] * (E->viscosity.T[l-1] - temp));

                }
            }
        break;

    case 2:			/* eta = N_0 exp(-T/T_0) */
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];

                if(E->control.mat_control==0)
                    tempa = E->viscosity.N0[l-1];
                else if(E->control.mat_control==1)
                    tempa = E->viscosity.N0[l-1]*E->VIP[m][i];

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        temp += TT[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }

                    EEta[m][ (i-1)*vpts + jj ] = tempa*
                        exp( -temp / E->viscosity.T[l-1]);

                }
            }
        break;

    case 3:			/* eta = N_0 exp(E/(T+T_0) - E/(1+T_0)) */
	//fprintf(E->fp,"emax=%d\n",E->mesh.nel);
	//fprintf(E->fp,"nel=%d\n",E->mesh.elx*E->mesh.elz*E->mesh.ely);
	fp=fopen("filter_limit","r");
        if(!fp) {
              T_max=Tmaxd(E,E->T);
              T_min=Tmind(E,E->T);
              fp=fopen("filter_limit","w");
              fprintf(fp,"%f %f\n",T_max,T_min);
              fclose(fp);
        }
        else {
              fgets(input_s,1000,fp);
              sscanf(input_s,"%f %f",&T_max,&T_min);
              fclose(fp);
        }
        //one = T_max;

        age=find_age_in_MY(E);
        intage = age;
        age1=1.0*age;
        age2=age1+1.0;

        fp2=fopen("rheo.dat","r");
        if(fp2==NULL) 
	    rheo_trick = 0;
	else {
            fscanf(fp2,"%d",&(rheo_trick));
            fclose(fp2);
	}

       fp3=fopen("velo_trench","r");
        if(fp3==NULL)
            v_trench = 2.0;
        else {
            fscanf(fp3,"%f",&(v_trench));
            fclose(fp3);
        }
        /*if(E->parallel.me==0) {
            fprintf(E->fp,"v_trench=%f\n",v_trench);
        }*/


	for(m=1;m<=E->sphere.caps_per_proc;m++)
          for(kkk=1;kkk<=E->lmesh.noy;kkk++)
            for(jjj=1;jjj<=E->lmesh.nox;jjj++){
                if(E->sphere.caps > 1 && rheo_trick != 0) {
                    flag = 0;
                    /*flag1 = 0;*/
                    }

		flag1 = flag2 = 0;
                for(iii=E->lmesh.noz;iii>=1;iii--)  {
                    if(kkk == 1)
                         bd_k = 1;
                    else
                         bd_k = 2;
                    if(jjj == 1)
                         bd_j = 1;
                    else
                         bd_j = 2;
                    if(iii == 1)
                         bd_i = 0;
                    else
                         bd_i = 1;

                    i = (iii-bd_i) + (jjj-bd_j)*(E->lmesh.noz-1)
                                + (kkk-bd_k)*(E->lmesh.noz-1)*(E->lmesh.nox-1);

                    node = iii + (jjj-1)*E->lmesh.noz
                             + (kkk-1)*E->lmesh.noz*E->lmesh.nox;

		    nodeg=E->lmesh.nxs-1+jjj+(E->lmesh.nys+kkk-2)*E->mesh.nox;

                    theta = E->sx[m][1][node];
                    phi = E->sx[m][2][node];
                    r = E->sx[m][3][node];

		    l = E->mat[m][i];
                    tempa = E->viscosity.N0[l-1];

		    /* creat a smooth radial visc. profile */
                    // end of smooth

                    /* update internal VBC */
		    /*for(lv=E->mesh.gridmax;lv>=E->mesh.gridmin;lv--) {
		      if(r>0.982 && r<0.985) { */
                         /*E->NODE[lv][m][node] = E->NODE[lv][m][node] | VBX;
               	         E->NODE[lv][m][node] = E->NODE[lv][m][node] | VBY;
                         E->NODE[lv][m][node] = E->NODE[lv][m][node] & (~SBX);
                         E->NODE[lv][m][node] = E->NODE[lv][m][node] & (~SBY);*/
                     /*    if(lv==E->mesh.gridmax) {
                     	    E->sphere.cap[m].VB[1][node] = E->velo_1[nodeg];
                     	    E->sphere.cap[m].VB[2][node] = E->velo_2[nodeg];
		     	 } // lv statement 
                       } // r statement
                    }  */  // for loop


                    j = 0;

                    for(jj=1;jj<=vpts;jj++) {
                        temp3 = trench_viscosity_cap(r,E->flag_depth2[nodeg]);
                        if(EEta[m][(i-1)*vpts+jj] > temp3)
                            EEta[m][(i-1)*vpts+jj] = temp3;

                       /* add a weak boundary surrounding the box */
                        /*temp1 = E->viscosity.N0[l-1];
			if(l<3) 
                            temp = 0.01;
                        else 
                            temp = 0.01*temp1;
                        if(theta > E->control.theta_max-0.2) 
                            if(theta > E->control.theta_max-0.15) {
                                temp2 = temp1 + (temp-temp1)*(cos(pow((theta-(E->control.theta_max-0.15))/0.15,10)*3.14159)+1)/2;
                                EEta[m][(i-1)*vpts + jj] = temp2;
                            }
                            else {
                                temp2 = temp1 + (temp-temp1)*(cos(pow((theta-(E->control.theta_max-0.15))/0.05,3)*3.14159)+1)/2;
                                if(EEta[m][(i-1)*vpts + jj] > temp2) 
                                  EEta[m][(i-1)*vpts + jj] = temp2;
                            }
                        if(theta < E->control.theta_min+0.2) 
                            if(theta < E->control.theta_min+0.15) {
                                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.theta_min+0.15-theta)/0.15,10)*3.14159)+1)/2;
                                EEta[m][(i-1)*vpts + jj] = temp2;
                            }
                            else {
                                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.theta_min+0.15-theta)/0.05,3)*3.14159)+1)/2;
                                if(EEta[m][(i-1)*vpts + jj] > temp2)
                                  EEta[m][(i-1)*vpts + jj] = temp2;
                            } 
                        if(phi > E->control.fi_max-0.2)
                            if(phi > E->control.fi_max-0.15) {
                                temp2 = temp1+(temp-temp1)*(cos(pow((phi-(E->control.fi_max-0.15))/0.15,10)*3.14159)+1)/2;
                                if(theta <= E->control.theta_max-0.03 && theta >= E->control.theta_min+0.03)
                                  EEta[m][(i-1)*vpts + jj] = temp2; 
                            }
                            else if(theta <= E->control.theta_max-0.05 && theta >= E->control.theta_min+0.05){
                                temp2 = temp1+(temp-temp1)*(cos(pow((phi-(E->control.fi_max-0.15))/0.05,3)*3.14159)+1)/2;
                                if(EEta[m][(i-1)*vpts + jj] > temp2)
                                  EEta[m][(i-1)*vpts + jj] = temp2;
                            }
                        if(phi < E->control.fi_min+0.2)
                           if(phi < E->control.fi_min+0.15) {
                                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.fi_min+0.15-phi)/0.15,10)*3.14159)+1)/2;
                                if(theta <= E->control.theta_max-0.03 && theta >= E->control.theta_min+0.03)
                                  EEta[m][(i-1)*vpts + jj] = temp2;
                           }
                           else if(theta <= E->control.theta_max-0.05 && theta >= E->control.theta_min+0.05){
                                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.fi_min+0.15-phi)/0.05,3)*3.14159)+1)/2;
                                if(EEta[m][(i-1)*vpts + jj] > temp2)
                                  EEta[m][(i-1)*vpts + jj] = temp2;
                            } */


			/* add a plume at the left end of the box */
			/*if(fabs(r-0.95)<0.04 && fabs(phi-0.25)<0.04 && fabs(age-E->control.start_age)<0.5){
                            dist1 = sqrt(pow((r-0.95),2)+pow((phi-0.25),2));
                            temp2 = 0.15*(cos(dist1/0.04*3.1416)+1)/2.0;
			    if(dist1 <= 0.04)
                               E->T[m][node] = E->control.lith_age_mantle_temp+temp2;
			}*/

			/* add a weak top layer above oceanic plate */
			/*if(E->age_t[nodeg]>0.0 && E->sx[m][3][E->ien[m][i].node[1]]>0.997)
			  if(E->mesh.topvbc == 3.0) 
    	                     EEta[m][ (i-1)*vpts + jj ] = 0.01; */

                      } // end of jj

             } // end of iii

      } // end of jjj

      /* define weak plate boundaries from imposed surface velocities */
      /*if(E->mesh.topvbc == 1) { // && E->monitor.solution_cycles>0) {
         weak_plate_boundary_from_velocities(E,EEta);
       }*/

      break;


    case 4:

        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];
		if(E->control.mat_control) /* moved this up here TWB */
		  tempa = E->viscosity.N0[l-1] * E->VIP[m][i];
		else
		  tempa = E->viscosity.N0[l-1];

                j = 0;

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                    zz[kk] = (1.-E->sx[m][3][E->ien[m][i].node[kk]]);
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    zzz=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        TT[kk]=max(TT[kk],zero);
                        temp += min(TT[kk],one) * E->N.vpt[GNVINDEX(kk,jj)];
                        zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }

                    /* The viscosity formulation (dimensional) is: visc=visc0*exp[(Ea+p*Va)/R*T]
                       Typical values for dry upper mantle are: Ea = 300 KJ/mol ; Va = 1.e-5 m^3/mol
                       T=T0+DT*T'; where DT - temperature contrast (from Rayleigh number)
                       T' - nondimensional temperature; T0 - surface tempereture (273 K)
                       T=DT*[(T0/DT) + T'] => visc=visc0*exp{(Ea+p*Va)/R*DT*[(T0/DT) + T']}
                       visc=visc0*exp{[(Ea/R*DT) + (p*Va/R*DT)]/[(T0/DT) + T']}
                       so: E->viscosity.E = Ea/R*DT ; E->viscosity.Z = Va/R*DT
                       p = zzz and E->viscosity.T = T0/DT */

		    EEta[m][ (i-1)*vpts + jj ] = tempa*
		      exp( (E->viscosity.E[l-1] +  E->viscosity.Z[l-1]*zzz )
			   / (E->viscosity.T[l-1]+temp) );

                }
            }
        break;


    case 5:			/* this still needs to be documented, who wrote this? */

        /* same as rheol 3, except alternative margin, VIP, formulation */
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=nel;i++)   {
                l = E->mat[m][i];

                tempa = E->viscosity.N0[l-1];
                j = 0;

                for(kk=1;kk<=ends;kk++) {
                    TT[kk] = E->T[m][E->ien[m][i].node[kk]];
                    zz[kk] = (1.-E->sx[m][3][E->ien[m][i].node[kk]]);
                }

                for(jj=1;jj<=vpts;jj++) {
                    temp=0.0;
                    zzz=0.0;
                    for(kk=1;kk<=ends;kk++)   {
                        TT[kk]=max(TT[kk],zero);
                        temp += min(TT[kk],one) * E->N.vpt[GNVINDEX(kk,jj)];
                        zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                    }

                    if(E->control.mat_control==0)
                        EEta[m][ (i-1)*vpts + jj ] = tempa*
                            exp( E->viscosity.E[l-1]/(temp+E->viscosity.T[l-1])
                                 - E->viscosity.E[l-1]/(one +E->viscosity.T[l-1]) );

                    if(E->control.mat_control==1) {
                    /*    visc1 = E->VIP[m][i];
                        visc2 = 2.0/(1./visc1 + 1.);
                        tempa_exp = tempa*
	                exp( E->viscosity.E[l-1]/(temp+E->viscosity.T[l-1])
		           - E->viscosity.E[l-1]/(one +E->viscosity.T[l-1]) );
                        visc1 = tempa*E->viscosity.max_value;
                        if(tempa_exp > visc1) tempa_exp=visc1;
                        EEta[m][ (i-1)*vpts + jj ] = visc2*tempa_exp;
                     */
		     
                       visc1 = E->VIP[m][i];
                       visc2 = tempa*
	               exp( E->viscosity.E[l-1]/(temp+E->viscosity.T[l-1])
		          - E->viscosity.E[l-1]/(one +E->viscosity.T[l-1]) );
                       if(visc1 <= 0.95 && E->sx[m][3][E->ien[m][i].node[jj]]>0.97) visc2=visc1;
                       EEta[m][ (i-1)*vpts + jj ] = visc2;
		      

                      }
		     
 		     // Lijun's mod
		     fi_trench = 0.75;
		     dip = 15.0;
		     dip *=3.14159/180.0;
		     fi = E->sx[m][2][E->ien[m][i].node[jj]];
		     rad = E->sx[m][3][E->ien[m][i].node[jj]];
                     if(fabs((1.0-rad)-tan(dip)*(fi-fi_trench-0.015))<0.005 && rad>0.98 || fi < 0.02 && rad>0.99 || fi > 0.77 && rad>0.985 && rad<0.995 || fi > 0.95 && rad>0.99){
		    //if(fi > fi_trench && rad>0.99 || fi < 0.02 && rad>0.99){
			
                          EEta[m][ (i-1)*vpts + jj ] = 0.001;
			  //E->T[m][E->ien[m][i].node[jj]] = 1.0-0.5*(1.0-E->T[m][E->ien[m][i].node[jj]]);
			  //E->T[m][E->ien[m][i].node[jj]] = 1.0-0.5*(1.0-temp);
                          //fprintf(stderr,"visc=%f\n",EEta[m][ (i-1)*vpts + jj ]);
                     }
                     // End
		     

                }
            }
        break;


    case 6:			/* eta = N_0 exp(E(T_0-T) + (1-z) Z_0 ) */

        for(m=1;m <= E->sphere.caps_per_proc;m++)
	  for(i=1;i <= nel;i++)   {

	    l = E->mat[m][i] - 1;

	    if(E->control.mat_control)
	      tempa = E->viscosity.N0[l] * E->VIP[m][i];
	    else
	      tempa = E->viscosity.N0[l];
	    j = 0;

	    for(kk=1;kk<=ends;kk++) {
	      TT[kk] = E->T[m][E->ien[m][i].node[kk]];
	      zz[kk] = (1.0 - E->sx[m][3][E->ien[m][i].node[kk]]);
	    }

	    for(jj=1;jj <= vpts;jj++) {
	      temp=0.0;zzz=0.0;
	      for(kk=1;kk <= ends;kk++)   {
		TT[kk]=max(TT[kk],zero);
		temp += min(TT[kk],one) * E->N.vpt[GNVINDEX(kk,jj)];
		zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];
	      }
	      EEta[m][ (i-1)*vpts + jj ] = tempa*
		exp( E->viscosity.E[l]*(E->viscosity.T[l] - temp) +
		     zzz *  E->viscosity.Z[l]);
	      //fprintf(stderr,"N0 %11g T %11g T0 %11g E %11g z %11g km Z %11g mat: %i log10(eta): %11g\n",
	      //      tempa,temp,E->viscosity.T[l],E->viscosity.E[l], zzz *6371 ,E->viscosity.Z[l],l+1,log10(EEta[m][ (i-1)*vpts + jj ]));
	    }
	  }
        break;




    }

    return;
}


void visc_from_S(E,EEta,propogate)
    struct All_variables *E;
    float **EEta;
    int propogate;
{
   float one,two,scale,stress_magnitude,depth,exponent1;
   float theta,phi,tempa,zz[9],TT[9],zzz,temp,viscE,viscT,zero=0.0,T_max,r;
   float *eedot;
   double t1=0, t2=0;
   double norm1=1.0, norm2=1.0e6;
   double adj_factor;
   double etads;

   void strain_rate_2_inv();
   int m,e,l,z,jj,kk;

   const int vpts = vpoints[E->mesh.nsd];
   const int ends = enodes[E->mesh.nsd];
   const int nel = E->lmesh.nel;

   eedot = (float *) malloc((2+nel)*sizeof(float));
   one = E->control.lith_age_mantle_temp;
   T_max = one;

   two = 2.0;
   /* added by Jiashun */
   adj_factor = pow(4.06e4/norm2, 2.0/3.0);

   for(m=1;m<=E->sphere.caps_per_proc;m++)  {
     fprintf(E->fp,"E->viscosity.sdepv_visited = %d\n", E->viscosity.sdepv_visited);
     if(E->viscosity.sdepv_visited){

       /* get second invariant for all elements */
       strain_rate_2_inv(E,m,eedot,1);
     }else{
       for(e=1;e<=nel;e++)     /* initialize with unity if no velocities around */
         eedot[e] = norm1;
       E->viscosity.sdepv_visited = 1;

     }
       /* eedot cannot be too small, or the viscosity will go to inf */
       for(e=1;e<=nel;e++){
         eedot[e] = max(eedot[e], 1.0e-16);
         /* Lijun add t1, Jiashun modify */
         t1=max(eedot[e],t1);
       }
       fprintf(E->fp,"t1 = %f\n", t1);
       /* Jiashun add maximum strain rate */
      for(e=1;e<=nel;e++){
         if(eedot[e]>1.0e8) eedot[e]=1.0e8;
       }
       if(t1<=1.0e-6){
         for(e=1;e<=nel;e++)
           eedot[e] = norm1;
       }

       /* Lijun add normalization */
       MPI_Allreduce(&t1, &t2,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);

       if(t2 > 1.0) {
          for(e=1;e<=nel;e++)
            eedot[e] = eedot[e]/norm2;
       }

       /* (Lijun add Formula) eta = pow(eta,1/n)*pow(epcilon_dot,(1-n)/n) */
       for(e=1;e<=nel;e++)   {
           phi = 0.5*(E->sx[m][2][E->ien[m][e].node[1]]+E->sx[m][2][E->ien[m][e].node[8]]);
           theta = 0.5*(E->sx[m][1][E->ien[m][e].node[1]]+E->sx[m][1][E->ien[m][e].node[8]]);
           /* Reads in num_mech*num_mat parameters with VISC_COMP */
            l = E->mat[m][e];
            tempa = E->viscosity.N0[l-1];
            viscE = E->viscosity.E[l-1];
            viscT = E->viscosity.T[l-1];

            for(kk=1;kk<=ends;kk++) {
                TT[kk] = E->T[m][E->ien[m][e].node[kk]];
                zz[kk] = (1.-E->sx[m][3][E->ien[m][e].node[kk]]);
            }

            for(jj=1;jj<=vpts;jj++) {

                temp=0.0;
                zzz=0.0;
                for(kk=1;kk<=ends;kk++)   {
                    TT[kk]=max(TT[kk],zero);
                    temp += min(TT[kk],T_max) * E->N.vpt[GNVINDEX(kk,jj)];
                    zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];
                }

            r = 1.0-zzz;

            exponent1= 1.0/E->viscosity.sdepv_expt[E->mat[m][e]-1];
            //fprintf(E->fp,"exponet1=%f\n",exponent1);
            scale=pow(eedot[e],exponent1-1.0);
            //etads=min(1e20, 1.0e-7*tempa*scale*exp( (E->viscosity.E[l-1] +  E->viscosity.Z[l-1]*zzz )/(E->viscosity.T[l-1]+temp) ));
	    etads=min(1e20, 1.0e-6*tempa*scale*exp( (E->viscosity.E[l-1] +  E->viscosity.Z[l-1]*zzz )/(E->viscosity.T[l-1]+temp) ));
            /* if(e%10==5)
 *                 fprintf(E->fp,"etads=%f,scale=%f,T=%f,one=%f,viscE=%f,viscT=%f,exponent=%f,temp=%f,zzz=%f\n",etads,scale,tempa*exp(viscE/(temp+viscT) - viscE/(one+viscT) ),one,viscE,viscT,(E->viscosity.E[l-1] +  E->viscosity.Z[l-1]*zzz )/(E->viscosity.T[l-1]+temp),temp,zzz); */

           /*if(theta > E->control.theta_min+0.1 && theta < E->control.theta_max-0.1 && phi > E->control.fi_min+0.1 && 
 *                 phi < E->control.fi_max-0.1 && r<0.99 && temp>=0.6*E->control.lith_age_mantle_temp) { */
           if(r<0.99 && temp>=0.6*E->control.lith_age_mantle_temp) {
               if(E->viscosity.sdepv_expt[E->mat[m][e]-1]!=1)
                   EEta[m][(e-1)*vpts + jj] = etads*EEta[m][(e-1)*vpts + jj]/(etads+EEta[m][(e-1)*vpts + jj]);

               }
           }
       }
       //fprintf(E->fp,"EEta[3000] = %f\n", EEta[m][3000]);
   }

   free ((void *)eedot);
   return;
}


void visc_from_S2(E,EEta,propogate)
    struct All_variables *E;
    float **EEta;
    int propogate;
{
   float one,two,scale,stress_magnitude,depth,exponent1;
   float *eedot;
   double t1=0, t2=0;
   double norm1=1.0, norm2=1.0e6;
   double adj_factor;

   void strain_rate_2_inv();
   int m,e,l,z,jj,kk;

   const int vpts = vpoints[E->mesh.nsd];
   const int nel = E->lmesh.nel;

   eedot = (float *) malloc((2+nel)*sizeof(float));
   one = 1.0;
   two = 2.0;
   /* added by Jiashun */
   adj_factor = pow(4.06e4/norm2, 2.0/3.0);

   for(m=1;m<=E->sphere.caps_per_proc;m++)  {
     fprintf(E->fp,"E->viscosity.sdepv_visited = %d\n", E->viscosity.sdepv_visited);
     if(E->viscosity.sdepv_visited){

       /* get second invariant for all elements */
       strain_rate_2_inv(E,m,eedot,1);
     }else{
       for(e=1;e<=nel;e++)     /* initialize with unity if no velocities around */
         eedot[e] = norm1;
       E->viscosity.sdepv_visited = 1;

     }
       /* eedot cannot be too small, or the viscosity will go to inf */
       for(e=1;e<=nel;e++){
         eedot[e] = max(eedot[e], 1.0e-16);
         /* Lijun add t1, Jiashun modify */
         t1=max(eedot[e],t1);
       }
       fprintf(E->fp,"t1 = %f\n", t1);
       /* Jiashun add maximum strain rate */
      for(e=1;e<=nel;e++){
         if(eedot[e]>1.0e8) eedot[e]=1.0e8;
       }
       if(t1<=1.0e-6){
         for(e=1;e<=nel;e++)
           eedot[e] = norm1;
       }

       /* Lijun add normalization */
       MPI_Allreduce(&t1, &t2,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);

       if(t2 > 1.0) {
          for(e=1;e<=nel;e++)
	    eedot[e] = eedot[e]/norm2;
       }

       /* (Lijun add Formula) eta = pow(eta,1/n)*pow(epcilon_dot,(1-n)/n) */
       for(e=1;e<=nel;e++)   {
           exponent1= one/E->viscosity.sdepv_expt[E->mat[m][e]-1];
           scale=pow(eedot[e],exponent1-one);
           for(jj=1;jj<=vpts;jj++) {
               t1 = scale*pow(EEta[m][(e-1)*vpts+jj],exponent1)*adj_factor;
               if(E->viscosity.sdepv_expt[E->mat[m][e]-1]!=1)
		 //if(E->trace.ntracer_flavor[m][0][e] > 0.0)
                   EEta[m][(e-1)*vpts + jj] = t1*EEta[m][(e-1)*vpts + jj]/(t1+EEta[m][(e-1)*vpts + jj]);
    
           }
       }
       fprintf(E->fp,"EEta[3000] = %f\n", EEta[m][3000]);
   }

   free ((void *)eedot);
   return;
}


void visc_from_S0(E,EEta,propogate)
     struct All_variables *E;
     float **EEta;
     int propogate;
{
    float one,two,scale,stress_magnitude,depth,exponent1;
    float *eedot,vtemp;
    double t1, t2;

    void strain_rate_2_inv();
    int m,e,l,z,jj,kk;

    const int vpts = vpoints[E->mesh.nsd];
    const int nel = E->lmesh.nel;

    eedot = (float *) malloc((2+nel)*sizeof(float));
    one = 1.0;
    two = 2.0;

    for(m=1;m<=E->sphere.caps_per_proc;m++)  {
      if(E->viscosity.sdepv_visited){
	
        // get second invariant for all elements 
        strain_rate_2_inv(E,m,eedot,1);
      }else{
	for(e=1;e<=nel;e++)	// initialize with unity if no velocities around 
	  eedot[e] = 1.0;
	E->viscosity.sdepv_visited = 1;

      }
        // eedot cannot be too small, or the viscosity will go to inf 
	for(e=1;e<=nel;e++){
          eedot[e] = max(eedot[e], 1.0e-16); 
	  /* Lijun add t1 */
	  t1=max(eedot[e],1e-16);
	}

	/* Lijun add normalization */
        MPI_Allreduce(&t1, &t2,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);
        if(E->parallel.me == 0) {
           fprintf(E->fp,"peak strain rate @ proc %d = %f\n", E->parallel.me, t1);
           fprintf(E->fp,"global max strain rate = %f\n", t2);
	   fflush(E->fp);
        }
        if(t2 > 1.0) {
           for(e=1;e<=nel;e++)
               eedot[e] = eedot[e]/1e6;
        }


	// (Lijun put) Formula: eta = pow(eta,1/n)*pow(epcilon_dot,1/n-1)
        for(e=1;e<=nel;e++)   {
            exponent1= one/E->viscosity.sdepv_expt[E->mat[m][e]-1];
            scale=pow(eedot[e],exponent1-one);
            for(jj=1;jj<=vpts;jj++) {
		t1 = scale*pow(EEta[m][(e-1)*vpts+jj],exponent1);
		EEta[m][(e-1)*vpts + jj] = t1*EEta[m][(e-1)*vpts + jj]/(t1+EEta[m][(e-1)*vpts + jj]);
	    }
        }
    }

    free ((void *)eedot);
    return;
}


void visc_from_S1(E,EEta,propogate)
     struct All_variables *E;
     float **EEta;
     int propogate;
{
    float one,two,scale,stress_magnitude,depth,exponent1;
    float *eedot;
    double t1=0, t2=0;
    double norm1=1.0, norm2=1.0e6;
    double adj_factor;

    void strain_rate_2_inv();
    int m,e,l,z,jj,kk;

    const int vpts = vpoints[E->mesh.nsd];
    const int nel = E->lmesh.nel;

    eedot = (float *) malloc((2+nel)*sizeof(float));
    one = 1.0;
    two = 2.0;
    /* added by Jiashun */
    adj_factor = pow(4.06e4/norm2, 2.0/3.0);

    for(m=1;m<=E->sphere.caps_per_proc;m++)  {
      fprintf(E->fp,"E->viscosity.sdepv_visited = %d\n", E->viscosity.sdepv_visited);
      if(E->viscosity.sdepv_visited){

        /* get second invariant for all elements */
        strain_rate_2_inv(E,m,eedot,1);
      }else{
        for(e=1;e<=nel;e++)     /* initialize with unity if no velocities around */
          eedot[e] = norm1;
        E->viscosity.sdepv_visited = 1;

      }
        /* eedot cannot be too small, or the viscosity will go to inf */
        for(e=1;e<=nel;e++){
          eedot[e] = max(eedot[e], 1.0e-16);
          /* Lijun add t1, Jiashun modify */
          t1=max(eedot[e],t1);
        }
        fprintf(E->fp,"t1 = %f\n", t1);
        /* Jiashun add maximum strain rate */
        for(e=1;e<=nel;e++){
          if(eedot[e]>1.0e8) eedot[e]=1.0e8;
        }
        if(t1<=1.0e-6){
          for(e=1;e<=nel;e++)
            eedot[e] = norm1;
        }
        /* Lijun add normalization */
        MPI_Allreduce(&t1, &t2,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);

        if(t2 > 1.0) {
           for(e=1;e<=nel;e++)
             //eedot[e] = eedot[e]/t1*100;
             eedot[e] = eedot[e]/norm2;
        }

        // (Lijun add Formula) eta = pow(eta,1/n)*pow(epcilon_dot,(1-n)/n)
        for(e=1;e<=nel;e++)   {
            exponent1= one/E->viscosity.sdepv_expt[E->mat[m][e]-1];
            //fprintf(E->fp,"exponet1=%f\n",exponent1);
            scale=pow(eedot[e],exponent1-one);
            for(jj=1;jj<=vpts;jj++) {
                t1 = scale*pow(EEta[m][(e-1)*vpts+jj],exponent1)*adj_factor;
                if(E->viscosity.sdepv_expt[E->mat[m][e]-1]!=1)
                    EEta[m][(e-1)*vpts + jj] = t1*EEta[m][(e-1)*vpts + jj]/(t1+EEta[m][(e-1)*vpts + jj]);
            }
        }
        fprintf(E->fp,"EEta[3000] = %f\n", EEta[m][3000]);
    }

    free ((void *)eedot);
    return;

}


void visc_from_P(E,EEta,oldEEta)

     struct All_variables *E;
     float **EEta, **oldEEta;
{
    float *eedot,zz[9],zzz,tau,eta_p,eta_new;
    float theta,phi,rad,age,v_trench,dist,age1;
    float find_age_in_MY();
    double t1,t2;
    int m,e,l,z,ii,jj,kk,p,iii,jjj,node,nodeg;
    const int oc=1,obc=2,ol=3,opl=4,oecl=5,weakarc=6,cuc=7,clc=8,cul=9,cml=10,cll=11,cratuc=12,cratlc=13,cratul=14,cratml=15,cratll=16,cecl=17,chem=18;
    FILE *fp1;

    const int vpts = vpoints[E->mesh.nsd];
    const int nel = E->lmesh.nel;
    const int ends = enodes[E->mesh.nsd];

    void strain_rate_2_inv();

    eedot = (float *) malloc((2+nel)*sizeof(float));

    if (E->control.lith_age_time) {
      age=find_age_in_MY(E);

      fp1=fopen("velo_trench","r");
      if(fp1==NULL)
        v_trench = -2.0;
      else {
        fscanf(fp1,"%f",&(v_trench));
        fclose(fp1);
      }

      //fi = 0.5+v_trench*(3.14159/(11.1*180.0))*(E->control.start_age-age);
    } /* end of if loop */
   
    /*if(E->monitor.solution_cycles == 0) {
        oldEEta=(float*) malloc((nel*vpts+1)*sizeof(float));
    }*/

    for(m=1;m<=E->sphere.caps_per_proc;m++)  {

      if(E->viscosity.pdepv_visited){

        strain_rate_2_inv(E,m,eedot,1); /* get second invariant for all elements */

      }else{
        for(e=1;e<=nel;e++)     /* initialize with unity if no velocities around */
          eedot[e] = 1.0;
        if(m == E->sphere.caps_per_proc)
          E->viscosity.pdepv_visited = 1;
        if((E->parallel.me == 0)&&(E->control.verbose)){
          for(e=0;e < E->viscosity.num_mat;e++)
            fprintf(stderr,"num mat: %i a: %g b: %g y: %g\n",
                    e,E->viscosity.pdepv_a[e],E->viscosity.pdepv_b[e],E->viscosity.pdepv_y[e]);
        }
      }

      /* Lijun add normalization */
      /* eedot cannot be too small, or the viscosity will go to inf */
      for(e=1;e<=nel;e++){
         eedot[e] = max(eedot[e], 1.0e-16);
         /* Lijun add t1 */
         t1=max(eedot[e],1e-16);
      }
      MPI_Allreduce(&t1, &t2,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);
      /*if(E->parallel.me == 0) {
         fprintf(E->fp,"peak strain rate @ proc %d = %f\n", E->parallel.me, t1);
         fprintf(E->fp,"global max strain rate = %f\n", t2);
         fflush(E->fp);
      }*/
      if(t2 > 1.0) {
         for(e=1;e<=nel;e++)
           eedot[e] = eedot[e]/1e4;
      }
      /* end of Lijun addition */


      for(e=1;e <= nel;e++)   { /* loop through all elements */

        l = E->mat[m][e] -1 ;   /* material of this element */
	node = E->ien[m][e].node[1];
        iii = node/(E->lmesh.nox*E->lmesh.noz)+1;
        jjj = (node-(iii-1)*E->lmesh.nox*E->lmesh.noz)/E->lmesh.noz+1;
        nodeg = E->lmesh.nxs-1+jjj+(E->lmesh.nys+iii-2)*E->mesh.nox;
	rad = 0.5*(E->sx[m][3][E->ien[m][e].node[1]]+E->sx[m][3][E->ien[m][e].node[8]]);
        phi = 0.5*(E->sx[m][2][E->ien[m][e].node[1]]+E->sx[m][2][E->ien[m][e].node[8]]);
	//dist = E->flag_depth2[nodeg]*1000.0/6371.0;
	dist = fabs(E->flag_depth2[nodeg])*1000.0/6371.0;
	age1 = E->age_t[nodeg]*E->data.scalet;

        for(kk=1;kk <= ends;kk++) /* nodal depths */
          zz[kk] = (1.0 - E->sx[m][3][E->ien[m][e].node[kk]]); /* for depth, zz = 1 - r */

        for(jj=1;jj <= vpts;jj++){ /* loop through integration points */

          zzz = 0.0;            /* get mean depth of integration point */
          for(kk=1;kk<=ends;kk++)
            zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];

          /* depth dependent yield stress */
          //tau = E->viscosity.pdepv_a[l] + zzz * E->viscosity.pdepv_b[l];

          /* min of depth dep. and constant yield stress */
          tau = E->viscosity.pdepv_y[l];

          /* yield viscosity */
	  eta_p = tau/(2.0 * eedot[e] + 1e-7); /* + E->viscosity.pdepv_offset; */

          if(E->viscosity.pdepv_eff){
            /* two dashpots in series */
            eta_new  = 1.0/(1.0/EEta[m][ (e-1)*vpts + jj ] + 1.0/eta_p);
           }else{
             /* min viscosities*/
             eta_new  = min(EEta[m][ (e-1)*vpts + jj ], eta_p);
           }

	   /* record previous */
	   oldEEta[m][ (e-1)*vpts + jj ] =  EEta[m][ (e-1)*vpts + jj ];

	   /* yielding within the cold slab */
            if(E->T[m][E->ien[m][e].node[1]]<E->control.lith_age_mantle_temp && rad>0.9) {
		if(dist<0.1) {
		    for(ii=oc;ii<=oecl;ii++) {
		        if(E->trace.ntracer_flavor[m][ii][e]>0.0 && EEta[m][(e-1)*vpts + jj]>eta_new)
		            EEta[m][(e-1)*vpts + jj] = eta_new;
		    }
		}
            }
	  
	    /* calculate viscosity change due to plasticity */
	    oldEEta[m][ (e-1)*vpts + jj ] =  EEta[m][(e-1)*vpts+jj]/oldEEta[m][(e-1)*vpts+jj];
	    if(fabs(dist)<0.05) 
	      oldEEta[m][ (e-1)*vpts + jj ] = 1.0;

        /*fprintf(E->fp,"e=%d, EEta[%d]=%f\n",e,jj,EEta[m][(e-1)*vpts+jj]);*/

        } /* end integration point loop */
      } /* end element loop */

    } /* end caps loop */
    free ((void *)eedot);


    return;
}




void visc_from_P2(E,EEta) /* "plasticity" implementation

			 viscosity will be limited by a yield stress

			 \sigma_y  = min(a + b * (1-r), y)

			 where a,b,y are parameters input via pdepv_a,b,y

			 and

			 \eta_y = \sigma_y / (2 \eps_II)

			 where \eps_II is the second invariant. Then

			 \eta_eff = (\eta_0 \eta_y)/(\eta_0 + \eta_y)

			 for pdepv_eff = 1

			 or

			 \eta_eff = min(\eta_0,\eta_y)

			 for pdepv_eff = 0

			 where \eta_0 is the regular viscosity


			 TWB

			 */
     struct All_variables *E;
     float **EEta;
{
    float *eedot,zz[9],zzz,tau,eta_p,eta_new;
    int m,e,l,z,jj,kk;

    const int vpts = vpoints[E->mesh.nsd];
    const int nel = E->lmesh.nel;
    const int ends = enodes[E->mesh.nsd];

    void strain_rate_2_inv();

    eedot = (float *) malloc((2+nel)*sizeof(float));

    for(m=1;m<=E->sphere.caps_per_proc;m++)  {

      if(E->viscosity.pdepv_visited){

        strain_rate_2_inv(E,m,eedot,1);	/* get second invariant for all elements */

      }else{
	for(e=1;e<=nel;e++)	/* initialize with unity if no velocities around */
	  eedot[e] = 1.0;
	if(m == E->sphere.caps_per_proc)
	  E->viscosity.pdepv_visited = 1;
	if((E->parallel.me == 0)&&(E->control.verbose)){
	  for(e=0;e < E->viscosity.num_mat;e++)
	    fprintf(stderr,"num mat: %i a: %g b: %g y: %g\n",
		    e,E->viscosity.pdepv_a[e],E->viscosity.pdepv_b[e],E->viscosity.pdepv_y[e]);
	}
      }

      for(e=1;e <= nel;e++)   {	/* loop through all elements */

	l = E->mat[m][e] -1 ;	/* material of this element */

	for(kk=1;kk <= ends;kk++) /* nodal depths */
	  zz[kk] = (1.0 - E->sx[m][3][E->ien[m][e].node[kk]]); /* for depth, zz = 1 - r */

	for(jj=1;jj <= vpts;jj++){ /* loop through integration points */

	  zzz = 0.0;		/* get mean depth of integration point */
	  for(kk=1;kk<=ends;kk++)
	    zzz += zz[kk] * E->N.vpt[GNVINDEX(kk,jj)];

	  /* depth dependent yield stress */
	  tau = E->viscosity.pdepv_a[l] + zzz * E->viscosity.pdepv_b[l];

	  /* min of depth dep. and constant yield stress */
	  tau = min(tau,  E->viscosity.pdepv_y[l]);

	  /* yield viscosity */
	  eta_p = tau/(2.0 * eedot[e] + 1e-7) + E->viscosity.pdepv_offset;


	  if(E->viscosity.pdepv_eff){
	    /* two dashpots in series */
	    eta_new  = 1.0/(1.0/EEta[m][ (e-1)*vpts + jj ] + 1.0/eta_p);
	  }else{
	    /* min viscosities*/
	    eta_new  = min(EEta[m][ (e-1)*vpts + jj ], eta_p);
	  }
	  //fprintf(stderr,"z: %11g mat: %i a: %11g b: %11g y: %11g ee: %11g tau: %11g eta_p: %11g eta_new: %11g eta_old: %11g\n",
	  //zzz,l,E->viscosity.pdepv_a[l], E->viscosity.pdepv_b[l],E->viscosity.pdepv_y[l],
	  //eedot[e],tau,eta_p,eta_new,EEta[m][(e-1)*vpts + jj]);
	  
 	  /* Lijun change to single flavor function */
            if (E->control.tracer && E->trace.ntracer_flavor[m][1][e] > 0.0) // number of flavor 0 tracers per elem.
	       EEta[m][(e-1)*vpts + jj] = eta_new;
	       //EEta[m][(e-1)*vpts + jj] = tau;
	  /* end of Lijun's change */

	  //EEta[m][(e-1)*vpts + jj] = eta_new;
        } /* end integration point loop */
      }	/* end element loop */

    } /* end caps loop */
    free ((void *)eedot);
    return;
}

/*

multiply with compositional factor which is determined by a geometric
mean average from the tracer composition, assuming two flavors and
compositions between zero and unity

*/
void visc_from_C1( E, EEta)
     struct All_variables *E;
     float **EEta;
{
  float comp,comp_fac,CC[9],tcomp,comp_mean;
  double vmean,cc_loc;
  int m,l,z,jj,kk,i,p,flavor_mean;


  const int vpts = vpoints[E->mesh.nsd];
  const int nel = E->lmesh.nel;
  const int ends = enodes[E->mesh.nsd];
  /*if(E->trace.nflavors != 2)
    myerror(E,"sorry, CDEPV only supports two flavors");
  if(E->composition.ncomp != 1)
    myerror(E,"CDEPV only supports one composition yet");
  */

  if(E->parallel.me==0) {
    fprintf(E->fp,"Number of composition is %d\n",E->composition.ncomp);
    fflush(E->fp);
  }

  for(m=1;m <= E->sphere.caps_per_proc;m++)  {
    for(i = 1; i <= nel; i++){
      /* determine composition of each of the nodes of the
	 element */
      for(kk = 1; kk <= ends; kk++){
	CC[kk] = E->composition.comp_node[m][0][E->ien[m][i].node[kk]];
	if(CC[kk] < 0) CC[kk]=0.0;
	if(CC[kk] > 1) CC[kk]=1.0;
      }

      flavor_mean = 0;
      comp_mean = 0.0;
      for(p=0;p<E->trace.nflavors;p++) {
         if(E->trace.ntracer_flavor[m][p][i]>comp_mean) {
              flavor_mean = p;
          }
      } /* end p loop */
      fprintf(E->fp,"i=%d,flavor=%d\n",i,flavor_mean);
      fflush(E->fp);  

      for(jj = 1; jj <= vpts; jj++){
	/* compute mean composition  */
	cc_loc = 0.0;
	for(kk = 1; kk <= ends; kk++)
	  cc_loc += CC[kk] * E->N.vpt[GNVINDEX(kk, jj)];

	/* geometric mean of viscosity */
        vmean = exp(cc_loc  * E->viscosity.cdepv_ff[flavor_mean] +
                    (1.0-cc_loc) * E->viscosity.cdepv_ff[0]);
        /* multiply the viscosity with this prefactor */
        EEta[m][ (i-1)*vpts + jj ] *= vmean;
      } /* end jj loop */
    } /* end el loop */
  } /* end cap */
}


void visc_from_C2(E,EEta,oldEEta)
     struct All_variables *E;
     float **EEta,**oldEEta;
{
  double vmean,v_now,cc_loc[10],CC[10][9],cbackground;
  int m,l,z,jj,kk,i,ii,p,q,node,nodeg;
  float v_trench,phi,rad,age,dist,T_m,tmp_eff;
  float find_age_in_MY();
  FILE *fp;


  const int vpts = vpoints[E->mesh.nsd];
  const int nel = E->lmesh.nel;
  const int ends = enodes[E->mesh.nsd];

  T_m = E->control.lith_age_mantle_temp;

  fp=fopen("velo_trench","r");
    if(fp==NULL)
        v_trench = 2.0;
    else {
        fscanf(fp,"%f",&(v_trench));
        fclose(fp);
  }

  age=find_age_in_MY(E);

  for(m=1;m <= E->sphere.caps_per_proc;m++)  {
    for(i = 1; i <= nel; i++){
        node = E->ien[m][i].node[1];
        ii = node/(E->lmesh.nox*E->lmesh.noz)+1;
        jj = (node-(ii-1)*E->lmesh.nox*E->lmesh.noz)/E->lmesh.noz+1;
        nodeg = E->lmesh.nxs-1+jj+(E->lmesh.nys+ii-2)*E->mesh.nox;
        age=E->age_t[nodeg]*E->data.scalet;
	dist = fabs(E->flag_depth2[nodeg])*1000.0/6371.0;

      /* determine composition of each of the nodes of the element */
        for(p=0; p<E->composition.ncomp; p++) {
            for(kk = 1; kk <= ends; kk++){
                CC[p][kk] = E->composition.comp_node[m][p][E->ien[m][i].node[kk]];
                if(CC[p][kk] < 0)CC[p][kk]=0.0;
                if(CC[p][kk] > 1)CC[p][kk]=1.0;
            }
        }
        for(jj = 1; jj <= vpts; jj++) {
            /* concentration of background material */
            cbackground = 1;
            for(p=0; p<E->composition.ncomp; p++) {
                /* compute mean composition  */
                cc_loc[p] = 0.0;
                for(kk = 1; kk <= ends; kk++) {
                    cc_loc[p] += CC[p][kk] * E->N.vpt[GNVINDEX(kk, jj)];
                }
                cbackground -= cc_loc[p];
            }

            /* geometric mean of viscosity */
            vmean = cbackground * E->viscosity.cdepv_ff[0];
            for(p=0; p<E->composition.ncomp; p++) {
		if(p>=8)
		    tmp_eff = E->viscosity.cdepv_ff[p+1];
		else
		    tmp_eff = 0.0;
                vmean += cc_loc[p] * tmp_eff;
            }
            vmean = exp(vmean);
            v_now = EEta[m][ (i-1)*vpts + jj ]*vmean;

            /* multiply the viscosity with this prefactor */
	    rad = 0.5*(E->sx[m][3][E->ien[m][i].node[1]]+E->sx[m][3][E->ien[m][i].node[8]]);
	    phi = 0.5*(E->sx[m][2][E->ien[m][i].node[1]]+E->sx[m][2][E->ien[m][i].node[8]]);
		    
	    /* read in tracer-recorded low-viscosity structure in continent */
            for(p=8;p<E->composition.ncomp;p++) {
               if(E->trace.ntracer_flavor[m][p][i]>0.0 && E->monitor.solution_cycles>0 && E->sx[m][3][E->ien[m][i].node[1]]>0.89) {
                   EEta[m][ (i-1)*vpts + jj ] *= vmean;
               } 
            }  /* end of p loop */

        } /* end jj loop */
    } /* end el loop */
  } /* end cap */
}


void visc_from_C(E,EEta,oldEEta)
     struct All_variables *E;
     float **EEta,**oldEEta;
{
  double vmean,v_now,cc_loc[30],CC[30][9],cbackground;
  int m,l,z,jj,kk,i,ii,p,q,node,nodeg;
  float v_trench,phi,rad,age,T_m;
  float dist,flag_depth;
  float find_age_in_MY();
  const int oc=1,obc=2,ol=3,opl=4,oecl=5,weakarc=6,cuc=7,clc=8,cul=9,cml=10,cll=11,cratuc=12,cratlc=13,cratul=14,cratml=15,cratll=16,cecl=17,chem=18;
  FILE *fp;


  const int vpts = vpoints[E->mesh.nsd];
  const int nel = E->lmesh.nel;
  const int ends = enodes[E->mesh.nsd];

  T_m = E->control.lith_age_mantle_temp;

  fp=fopen("velo_trench","r");
    if(fp==NULL)
        v_trench = 2.0;
    else {
        fscanf(fp,"%f",&(v_trench));
        fclose(fp);
  }

  age=find_age_in_MY(E);

  for(m=1;m <= E->sphere.caps_per_proc;m++)  {
    for(i = 1; i <= nel; i++){
        node = E->ien[m][i].node[1];
        ii = node/(E->lmesh.nox*E->lmesh.noz)+1;
        jj = (node-(ii-1)*E->lmesh.nox*E->lmesh.noz)/E->lmesh.noz+1;
        nodeg = E->lmesh.nxs-1+jj+(E->lmesh.nys+ii-2)*E->mesh.nox;
        age=E->age_t[nodeg]*E->data.scalet;
	dist = fabs(E->flag_depth2[nodeg])*1000.0/6371.0;

      /* determine composition of each of the nodes of the element */
        for(p=0; p<E->composition.ncomp; p++) {
            for(kk = 1; kk <= ends; kk++){
                CC[p][kk] = E->composition.comp_node[m][p][E->ien[m][i].node[kk]];
                if(CC[p][kk] < 0)CC[p][kk]=0.0;
                if(CC[p][kk] > 1)CC[p][kk]=1.0;
            }
        }
        for(jj = 1; jj <= vpts; jj++) {
            /* concentration of background material */
            cbackground = 1;
            for(p=0; p<E->composition.ncomp; p++) {
                /* compute mean composition  */
                cc_loc[p] = 0.0;
                for(kk = 1; kk <= ends; kk++) {
                    cc_loc[p] += CC[p][kk] * E->N.vpt[GNVINDEX(kk, jj)];
                }
                cbackground -= cc_loc[p];
            }

	    rad = 0.5*(E->sx[m][3][E->ien[m][i].node[1]]+E->sx[m][3][E->ien[m][i].node[8]]);
	    phi = 0.5*(E->sx[m][2][E->ien[m][i].node[1]]+E->sx[m][2][E->ien[m][i].node[8]]);
            /* geometric mean of viscosity */
            vmean = cbackground * E->viscosity.cdepv_ff[0];
            for(p=0; p<E->composition.ncomp; p++) {
		if(p==0 && age>380.0 && dist>0.05 && rad>0.985)
		    continue;
                vmean += cc_loc[p] * E->viscosity.cdepv_ff[p+1];
            }
            vmean = exp(vmean);
            v_now = EEta[m][ (i-1)*vpts + jj ]*vmean;

	    /* multiply the viscosity with this prefactor */
            /*if(E->trace.ntracer_flavor[m][oc][i]>0.0) {
               if(dist<0.01 || (age>380.0 && (dist<0.05 || rad<0.985))) {
                if(rad>0.97) {
                      EEta[m][ (i-1)*vpts + jj ] *= vmean;
                      if(EEta[m][ (i-1)*vpts +jj]>0.05) EEta[m][(i-1)*vpts+jj] = 0.05;
                   }
                }
               else if(dist<0.01 || (age<380.0 && E->flag_depth2[nodeg]*1000.0/6371.0>-0.05 && E->flag_depth2[nodeg]*1000.0/6371.0<0.0) || (age<380.0 && dist>=0.05 && rad<0.985)) {
                if(rad>0.97) {
                      EEta[m][ (i-1)*vpts + jj ] *= vmean;
                      if(EEta[m][ (i-1)*vpts +jj]>0.05) EEta[m][(i-1)*vpts+jj] = 0.05;
                }
               }
            }*/
            //else if(rad>0.96 && (dist>0.03 && age>380.0)) //(dist>0.05 && age>380.0))
	    /*else if(E->trace.ntracer_flavor[m][3][i]>0.0) {
	       if(rad>0.97)
		EEta[m][ (i-1)*vpts + jj ] *= vmean;
	    }
	    else if(rad>0.96 && dist>0.03)
                EEta[m][ (i-1)*vpts + jj ] *= vmean;
            else if(rad<0.997)
                EEta[m][ (i-1)*vpts + jj ] *= vmean;*/
	   // else if(rad>0.896)
            EEta[m][ (i-1)*vpts + jj ] *= vmean;
		    
	    /* read in tracer-recorded low-viscosity structure in continent */
            /*for(p=10;p<E->composition.ncomp;p++) {
               if(E->trace.ntracer_flavor[m][p+1][i]>0.0 && E->monitor.solution_cycles>0 && E->sx[m][3][E->ien[m][i].node[1]]>0.96) {
                   if(EEta[m][(i-1)*vpts + jj] > oldEEta[m][(i-1)*vpts+jj])
			EEta[m][(i-1)*vpts + jj] = oldEEta[m][(i-1)*vpts+jj];
               } 
            }*/  /* end of p loop */

        } /* end jj loop */
    } /* end el loop */
  } /* end cap */
}


void strain_rate_2_inv(E,m,EEDOT,SQRT)
     struct All_variables *E;
     float *EEDOT;
     int m,SQRT;
{
    void get_global_shape_fn();
    void velo_from_element();
    void construct_c3x3matrix_el();
    void get_ba_p();

    struct Shape_function GN;
    struct Shape_function_dA dOmega;
    struct Shape_function_dx GNx;

    double edot[4][4], rtf[4][9];
    double theta;
    double ba[9][9][4][7];
    float VV[4][9], Vxyz[7][9], dilation[9];

    int e, i, j, p, q, n;

    const int nel = E->lmesh.nel;
    const int dims = E->mesh.nsd;
    const int ends = enodes[dims];
    const int lev = E->mesh.levmax;
    const int ppts = ppoints[dims];
    const int sphere_key = 1;


    for(e=1; e<=nel; e++) {

        /* get shape function on presure gauss points */
        get_global_shape_fn(E, e, &GN, &GNx, &dOmega, 2,
                                sphere_key, rtf, lev, m);

        velo_from_element(E, VV, m, e, sphere_key);

        theta = rtf[1][1];


        /* Vxyz is the strain rate vector, whose relationship with
         * the strain rate tensor (e) is that:
         *    Vxyz[1] = e11
         *    Vxyz[2] = e22
         *    Vxyz[3] = e33
         *    Vxyz[4] = 2*e12
         *    Vxyz[5] = 2*e13
         *    Vxyz[6] = 2*e23
         * where 1 is theta, 2 is phi, and 3 is r
         */
        for(j=1; j<=ppts; j++) {
            Vxyz[1][j] = 0.0;
            Vxyz[2][j] = 0.0;
            Vxyz[3][j] = 0.0;
            Vxyz[4][j] = 0.0;
            Vxyz[5][j] = 0.0;
            Vxyz[6][j] = 0.0;
            dilation[j] = 0.0;
        }

        if ((theta < 0.09) || (theta > 3.05)) {
            /* When the element is close to the poles, use a more
             * precise method to compute the strain rate. */

            if ((e-1)%E->lmesh.elz==0) {
                construct_c3x3matrix_el(E,e,&E->element_Cc,&E->element_Ccx,lev,m,1);
            }

            get_ba_p(&(E->N), &GNx, &E->element_Cc, &E->element_Ccx,
                     rtf, E->mesh.nsd, ba);

            for(j=1;j<=ppts;j++)
                for(p=1;p<=6;p++)
                    for(i=1;i<=ends;i++)
                        for(q=1;q<=dims;q++) {
                            Vxyz[p][j] += ba[i][j][q][p] * VV[q][i];
                        }

        }
        else {
            for(j=1; j<=ppts; j++) {
                for(i=1; i<=ends; i++) {
                    Vxyz[1][j] += (VV[1][i] * GNx.ppt[GNPXINDEX(0, i, j)]
                                   + VV[3][i] * E->N.ppt[GNPINDEX(i, j)])
                        * rtf[3][j];
                    Vxyz[2][j] += ((VV[2][i] * GNx.ppt[GNPXINDEX(1, i, j)]
                                    + VV[1][i] * E->N.ppt[GNPINDEX(i, j)]
                                    * cos(rtf[1][j])) / sin(rtf[1][j])
                                   + VV[3][i] * E->N.ppt[GNPINDEX(i, j)])
                        * rtf[3][j];
                    Vxyz[3][j] += VV[3][i] * GNx.ppt[GNPXINDEX(2, i, j)];

                    Vxyz[4][j] += ((VV[1][i] * GNx.ppt[GNPXINDEX(1, i, j)]
                                    - VV[2][i] * E->N.ppt[GNPINDEX(i, j)]
                                    * cos(rtf[1][j])) / sin(rtf[1][j])
                                   + VV[2][i] * GNx.ppt[GNPXINDEX(0, i, j)])
                        * rtf[3][j];
                    Vxyz[5][j] += VV[1][i] * GNx.ppt[GNPXINDEX(2, i, j)]
                        + rtf[3][j] * (VV[3][i] * GNx.ppt[GNPXINDEX(0, i, j)]
                                       - VV[1][i] * E->N.ppt[GNPINDEX(i, j)]);
                    Vxyz[6][j] += VV[2][i] * GNx.ppt[GNPXINDEX(2, i, j)]
                        + rtf[3][j] * (VV[3][i]
                                       * GNx.ppt[GNPXINDEX(1, i, j)]
                                       / sin(rtf[1][j])
                                       - VV[2][i] * E->N.ppt[GNPINDEX(i, j)]);
                }
            }
        } /* end of else */

        if(E->control.inv_gruneisen != 0) {
            for(j=1; j<=ppts; j++)
                dilation[j] = (Vxyz[1][j] + Vxyz[2][j] + Vxyz[3][j]) / 3.0;
        }

        edot[1][1] = edot[2][2] = edot[3][3] = 0;
        edot[1][2] = edot[1][3] = edot[2][3] = 0;

        /* edot is 2 * (the deviatoric strain rate tensor) */
        for(j=1; j<=ppts; j++) {
            edot[1][1] += 2.0 * (Vxyz[1][j] - dilation[j]);
            edot[2][2] += 2.0 * (Vxyz[2][j] - dilation[j]);
            edot[3][3] += 2.0 * (Vxyz[3][j] - dilation[j]);
            edot[1][2] += Vxyz[4][j];
            edot[1][3] += Vxyz[5][j];
            edot[2][3] += Vxyz[6][j];
        }

        EEDOT[e] = edot[1][1] * edot[1][1]
            + edot[1][2] * edot[1][2] * 2.0
            + edot[2][2] * edot[2][2]
            + edot[2][3] * edot[2][3] * 2.0
            + edot[3][3] * edot[3][3]
            + edot[1][3] * edot[1][3] * 2.0;
    }

    if(SQRT)
	for(e=1;e<=nel;e++)
	    EEDOT[e] =  sqrt(0.5 *EEDOT[e]);
    else
	for(e=1;e<=nel;e++)
	    EEDOT[e] *=  0.5;

    return;
}


static void apply_low_visc_wedge_channel(struct All_variables *E, float **evisc)
{
    void parallel_process_termination();

    int i,j,m;
    const int vpts = vpoints[E->mesh.nsd];
    float *F;

    /* low viscosity channel/wedge require tracers to work */
    if(E->control.tracer == 0) {
        if(E->parallel.me == 0) {
            fprintf(stderr, "Error: low viscosity channel/wedge is turned on, "
                   "but tracer is off!\n");
            fprintf(E->fp, "Error: low viscosity channel/wedge is turned on, "
                   "but tracer is off!\n");
            fflush(E->fp);
        }
        parallel_process_termination();
    }


    F = (float *)malloc((E->lmesh.nel+1)*sizeof(float));
    for(i=1 ; i<=E->lmesh.nel ; i++)
        F[i] = 0.0;

    /* if low viscosity channel ... */
    if(E->viscosity.channel) {
        low_viscosity_channel_factor1(E, F, evisc);
	//low_viscosity_channel_factor2(E, F);
    }

    /* if low viscosity wedge ... */
    if(E->viscosity.wedge)
        low_viscosity_wedge_factor(E, F);


    for(i=1 ; i<=E->lmesh.nel ; i++) {
        if (F[i] != 0.0)
            for(m = 1 ; m <= E->sphere.caps_per_proc ; m++) {
                for(j=1;j<=vpts;j++) {
		   if(evisc[m][(i-1)*vpts + j] > F[i])
                      evisc[m][(i-1)*vpts + j] = F[i];
            }
        }
    }


    free(F);

    return;
}



static void low_viscosity_channel_factor1(struct All_variables *E, float *F, float **evisc)
{
    int i, ii, k, m, e, ee, count1,count2,iii1,jjj1,nodeg1,node1,iii2,jjj2,nodeg2,node2;
    int nz_min[NCS], nz_max[NCS];
    const int flavor = 1;
    double rad_mean, rr, width=E->viscosity.lv_channel_thickness, flag,flag_depth;
    float phi_mean,visc1,visc2,visc3,dist,age;

    visc1 = E->viscosity.lv_reduction;

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        /* find index of radius corresponding to lv_min_radius */
        for(e=1; e<=E->lmesh.elz; e++) {
            rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                              E->sx[m][3][E->ien[m][e].node[8]]);
            if(rad_mean >= E->viscosity.lv_min_radius) break;
        }
        nz_min[m] = e;

        /* find index of radius corresponding to lv_max_radius */
        for(e=E->lmesh.elz; e>=1; e--) {
            rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                              E->sx[m][3][E->ien[m][e].node[8]]);
            if(rad_mean <= E->viscosity.lv_max_radius) break;
        }
        nz_max[m] = e;
    }

    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(k=1; k<=E->lmesh.elx*E->lmesh.ely; k++) {
	    flag = 0.0; count1 = count2 = 0;
            for(i=nz_min[m]; i<=nz_max[m]; i++) {
                e = (k-1)*E->lmesh.elz + i;
                node1 = E->ien[m][e].node[1];
            	node2 = E->ien[m][e].node[8];
            	iii1 = node1/(E->lmesh.nox*E->lmesh.noz)+1;
            	jjj1 = (node1-(iii1-1)*E->lmesh.nox*E->lmesh.noz)/E->lmesh.noz+1;
            	nodeg1 = E->lmesh.nxs-1+jjj1+(E->lmesh.nys+iii1-2)*E->mesh.nox;
            	iii2 = node2/(E->lmesh.nox*E->lmesh.noz)+1;
            	jjj2 = (node2-(iii2-1)*E->lmesh.nox*E->lmesh.noz)/E->lmesh.noz+1;
            	nodeg2 = E->lmesh.nxs-1+jjj2+(E->lmesh.nys+iii2-2)*E->mesh.nox;
        	flag_depth=(E->flag_depth2[nodeg1]+E->flag_depth2[nodeg2])/2.0;
                rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                                  E->sx[m][3][E->ien[m][e].node[8]]);

        	phi_mean = 0.5 * (E->sx[m][2][E->ien[m][e].node[1]] +
				  E->sx[m][2][E->ien[m][e].node[8]]);
		dist = (fabs(E->flag_depth2[nodeg1])*1000.0/6371.0+fabs(E->flag_depth2[nodeg2])*1000.0/6371.0)/2.0;
		age = (E->age_t[nodeg1]+E->age_t[nodeg2])*E->data.scalet/2.0;

                /* determine if above the tracer layer (flag = 2.0) */
                if(E->trace.ntracer_flavor[m][flavor][e] > 0.0)
                    if(flag == 0.0) {
                        flag = 1.0;
		 	count1 = 1;  /* # of weak elem above each tracer */
                        count2 += 1; /* # of tracers in the same verticl colume */
                    }

                /* add a low viscosity channel above slab */
                if(flag == 1.0 && (dist<0.02 || age>380.0)) {
                  /* loop over elements above e */
                  //for(ii=i; ii<=E->lmesh.elz-0; ii++) {
                  for(ii=i; ii<=nz_max[m]; ii++) {
                    ee = (k-1)*E->lmesh.elz + ii;
                    rr = 0.5 * (E->sx[m][3][E->ien[m][ee].node[1]] +
                                E->sx[m][3][E->ien[m][ee].node[8]]);

                    if(rr>0.965)
                        visc2 = visc1;
                    else {
                        visc3 = evisc[m][(ee-1)*vpoints[E->mesh.nsd] + 1];
                        visc2 = visc1 + (visc3-visc1)*(1.0-(cos(pow((0.965-rr)/(0.965-E->viscosity.lv_min_radius),3)*3.14159)+1)/2.0);
                    }

                    /* if ee is within the channel */
                    if(rr <= rad_mean + E->viscosity.lv_channel_thickness) {
                        if(nz_max[m]-i>=3 && count2 <= 2) {
                           if(count1>=2 && count1<=4) {
			      //F[ee+1] = visc2;
                              F[ee] = visc2; 
                              F[ee-1] = visc2; 
                              //F[ee-2] = visc2;
                              count1 += 1;
                              flag = 0.0;
                           }
                           else {
                              count1 += 1;
                              flag = 0.0;
                           }
                        }
                        else if (count2 <= 2) {
                           if(count1<=2) {
                             F[ee] = visc2; 
                             F[ee-1] = visc2;
			     if(E->trace.ntracer_flavor[m][flavor][ee-2] > 0.0 )F[ee-2] = visc2; 
			     if(E->trace.ntracer_flavor[m][flavor][ee-3] > 0.0) F[ee-3] = visc2;
                             //if(dist>0.01 && age>380.0) F[ee-2] = visc2; 
			     //if(dist>0.02 && age>380.0) F[ee-3] = visc2;
                             count1 += 1;
                             flag = 0.0;
                           }
                           else {
                             count1 += 1;
                             flag = 0.0;
                           }
                        }
		   }
                 } /* end of ii loop */
                } /* end of if statement */
            } /* end of i loop */
	} /* end of k loop */

    return;
}



static void low_viscosity_channel_factor2(struct All_variables *E, float *F)
{
    int i, ii, k, m, e, ee;
    int nz_min[NCS], nz_max[NCS];
    const int flavor = 1;
    double rad_mean, rr;

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        /* find index of radius corresponding to lv_min_radius */
        for(e=1; e<=E->lmesh.elz; e++) {
            rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                              E->sx[m][3][E->ien[m][e].node[8]]);
            if(rad_mean >= E->viscosity.lv_min_radius) break;
        }
        nz_min[m] = e;

        /* find index of radius corresponding to lv_max_radius */
        for(e=E->lmesh.elz; e>=1; e--) {
            rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                              E->sx[m][3][E->ien[m][e].node[8]]);
            if(rad_mean <= E->viscosity.lv_max_radius) break;
        }
        nz_max[m] = e;
    }

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(k=1; k<=E->lmesh.elx*E->lmesh.ely; k++) {
            for(i=nz_min[m]; i<=nz_max[m]; i++) {
                e = (k-1)*E->lmesh.elz + i;

                rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                                  E->sx[m][3][E->ien[m][e].node[8]]);

                /* loop over elements below e */
                for(ii=i; ii>=nz_min[m]; ii--) {
                    ee = (k-1)*E->lmesh.elz + ii;

                    rr = 0.5 * (E->sx[m][3][E->ien[m][ee].node[1]] +
                                E->sx[m][3][E->ien[m][ee].node[8]]);

                    /* if ee has tracers in it and is within the channel */
                    if((E->trace.ntracer_flavor[m][flavor][ee] > 0) &&
                       (rad_mean <= rr + E->viscosity.lv_channel_thickness)) {
                           F[e] = E->viscosity.lv_reduction;
                           //break;
                       }
                }
            }
        }
    }

    return;
}


static void low_viscosity_wedge_factor(struct All_variables *E, float *F)
{
    int i, ii, k, m, e, ee;
    int nz_min[NCS], nz_max[NCS];
    const int flavor = 0;
    double rad_mean, rr;

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        /* find index of radius corresponding to lv_min_radius */
        for(e=1; e<=E->lmesh.elz; e++) {
            rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                              E->sx[m][3][E->ien[m][e].node[8]]);
            if(rad_mean >= E->viscosity.lv_min_radius) break;
        }
        nz_min[m] = e;

        /* find index of radius corresponding to lv_max_radius */
        for(e=E->lmesh.elz; e>=1; e--) {
            rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                              E->sx[m][3][E->ien[m][e].node[8]]);
            if(rad_mean <= E->viscosity.lv_max_radius) break;
        }
        nz_max[m] = e;
    }



    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(k=1; k<=E->lmesh.elx*E->lmesh.ely; k++) {
            for(i=nz_min[m]; i<=nz_max[m]; i++) {
                e = (k-1)*E->lmesh.elz + i;

                rad_mean = 0.5 * (E->sx[m][3][E->ien[m][e].node[1]] +
                                  E->sx[m][3][E->ien[m][e].node[8]]);

                /* loop over elements below e */
                for(ii=i; ii>=nz_min[m]; ii--) {
                    ee = (k-1)*E->lmesh.elz + ii;

                    /* if ee has tracers in it */
                    if(E->trace.ntracer_flavor[m][flavor][ee] > 0) {
                        F[e] = E->viscosity.lv_reduction;
                        break;
                    }
                }
            }
        }
    }


    /** debug **
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(e=1; e<=E->lmesh.nel; e++)
            fprintf(stderr, "lv_reduction: %d %e\n", e, F[e]);
    /**/

    return;
}



void weak_plate_boundary_from_velocities(E,EEta)
    struct All_variables *E;
    float **EEta; 
{                 
    int m,i,j,k,l,p,q,t,jj,node,nodeg,el,bd_i,bd_j,bd_k,n11,n12,n21,n22;
    int nox,noy,nox1,noy1,noz1,lev,flag;
    float v_grd11,v_grd12,v_grd21,v_grd22,age;
    float theta,phi,r,tempa,temp,temp1,temp2;
    float find_age_in_MY(); 
                  
    const int vpts = vpoints[E->mesh.nsd];
    const int dims=E->mesh.nsd;
              
    nox=E->mesh.nox;
    noy=E->mesh.noy;
    nox1=E->lmesh.nox;
    noy1=E->lmesh.noy;
    noz1=E->lmesh.noz; 
    lev=E->mesh.levmax;
    age=find_age_in_MY(E);
    temp = 0.2;  
               
    for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(k=1;k<=noy1;k++)
        for(j=1;j<=nox1;j++)    {
           nodeg = E->lmesh.nxs+j-1 + (E->lmesh.nys+k-2)*nox;
           temp1 = -1.0;
               
           for(p=1;p<=5;p++) {
              n11=nodeg-p; n12=nodeg+p; n21=nodeg-p*nox; n22=nodeg+p*nox;
              v_grd11 = fabs(E->velo_1[n11]-E->velo_1[n11+1]);
              v_grd12 = fabs(E->velo_1[n12]-E->velo_1[n12-1]);
              v_grd21 = fabs(E->velo_1[n21]-E->velo_1[n21+nox]);
              v_grd22 = fabs(E->velo_1[n22]-E->velo_1[n22-nox]);
              if(v_grd11>temp || v_grd12>temp || v_grd21>temp || v_grd22>temp) {
                temp1 = 0.01 + (10.0-0.01)*(1.0-cos(pow((p-1)/4.0,5)*3.14159/2));
              }
              if(temp1<0.0) {
                for(q=1;q<=p;q++) {
                  n11=nodeg-p-q*nox; n12=nodeg-p+q*nox;
                  n21=nodeg+p-q*nox; n22=nodeg+p+q*nox;
                  v_grd11 = fabs(E->velo_1[n11]-E->velo_1[n11+1+nox]);
                  v_grd12 = fabs(E->velo_1[n12]-E->velo_1[n12+1-nox]);
                  v_grd21 = fabs(E->velo_1[n21]-E->velo_1[n21-1+nox]);
                  v_grd22 = fabs(E->velo_1[n22]-E->velo_1[n22-1-nox]);
                  if(v_grd11>temp || v_grd12>temp || v_grd21>temp || v_grd22>temp)
                    temp1 = 0.01 + (10.0-0.01)*(1.0-cos(pow((q+p-1)/(4.0+q),5)*3.14159/2));
                  }
              }
              if(temp1<0.0) {
                for(t=1;t<=p;t++) {
                  n11=nodeg-t-p*nox; n12=nodeg-t+p*nox;
                  n21=nodeg+t-p*nox; n22=nodeg+t+p*nox;
                  v_grd11 = fabs(E->velo_1[n11]-E->velo_1[n11+1+nox]);
                  v_grd12 = fabs(E->velo_1[n12]-E->velo_1[n12+1-nox]);
                  v_grd21 = fabs(E->velo_1[n21]-E->velo_1[n21-1+nox]);
                  v_grd22 = fabs(E->velo_1[n22]-E->velo_1[n22-1-nox]);
                  if(v_grd11>temp || v_grd12>temp || v_grd21>temp || v_grd22>temp)
                    temp1 = 0.01 + (10.0-0.01)*(1.0-cos(pow((t+p-1)/(4.0+t),5)*3.14159/2));
                  }
              }
              if(temp1>0.0) p += 10;
           } //end of p

           if(temp1 > 0.0) {
             flag = 0; //0 mean not right on the subduction zone
             for(i=noz1;i>=1;i--)  {
               if(k == 1)
                 bd_k = 1;
               else
                 bd_k = 2;
               if(j == 1)
                 bd_j = 1;
               else
                 bd_j = 2;
               if(i == 1)
                 bd_i = 0;
               else
                 bd_i = 1;

               el = (i-bd_i) + (j-bd_j)*(noz1-1) + (k-bd_k)*(noz1-1)*(nox1-1);
               node = i + (j-1)*noz1 + (k-1)*noz1*nox1;

               theta = E->sx[m][1][node];
               phi = E->sx[m][2][node];
               r = E->sx[m][3][node];

               l = E->mat[m][el];
               tempa = E->viscosity.N0[l-1];

               if(r > 0.99) {
                    temp2 = temp1 + (E->viscosity.N0[1]-temp1)*(1.0-cos((1.0-r)/0.01*1.57));
                    for(jj=1;jj<=vpts;jj++) {
			//fprintf(stderr,"Before: rad=%f,temp2=%f, evisc=%f\n",r,temp2,EEta[m][(el-1)*vpts+jj]);
                        //temp2 = temp1 + (EEta[m][(el-1)*vpts+jj]-temp1)*(1.0-cos((1.0-r)/0.01*1.57));
                        if(i==noz1 && EEta[m][(el-1)*vpts+jj]<0.1)
                            flag = 1;
                        if(EEta[m][(el-1)*vpts+jj]>temp2 && flag==0) // && theta<=lat_max && theta>=lat_min)
                           //if(theta<lat_max+0.01 || r>0.99)
                                EEta[m][(el-1)*vpts+jj] = temp2;
                    }
               }
             } //end of i
           }
        } //end of j

  return;
}

void weak_plate_boundary_from_velocities_v2(E,EEta)
    struct All_variables *E;
    float **EEta;
{
    int m,i,j,k,l,p,q,t,jj,node,nodeg,el,bd_i,bd_j,bd_k,n11,n12,n21,n22;
    int nox,noy,nox1,noy1,noz1,lev,flag;
    float v_grd11,v_grd12,v_grd21,v_grd22,age;
    float theta,phi,r,tempa,temp,temp1,temp2,tf_dist;
    float find_age_in_MY();

    const int vpts = vpoints[E->mesh.nsd];
    const int dims=E->mesh.nsd;

    nox=E->mesh.nox;
    noy=E->mesh.noy;
    nox1=E->lmesh.nox;
    noy1=E->lmesh.noy;
    noz1=E->lmesh.noz;
    lev=E->mesh.levmax;
    age=find_age_in_MY(E);
    temp = 0.2;

    for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(k=1;k<=noy1;k++)
        for(j=1;j<=nox1;j++)    {
           nodeg = E->lmesh.nxs+j-1 + (E->lmesh.nys+k-2)*nox;
           temp1 = -1.0;

	   if(fabs(E->flag_depth2[nodeg])<0.1)
		continue;

	   tf_dist = fabs(E->tf_depth[nodeg]);
	   if(tf_dist <= 0.99) {
	     for(i=noz1;i>=1;i--)  {
               if(k == 1)
                 bd_k = 1;
               else
                 bd_k = 2;
               if(j == 1)
                 bd_j = 1;
               else
                 bd_j = 2;
               if(i == 1)
                 bd_i = 0;
               else
                 bd_i = 1;

               el = (i-bd_i) + (j-bd_j)*(noz1-1) + (k-bd_k)*(noz1-1)*(nox1-1);
               node = i + (j-1)*noz1 + (k-1)*noz1*nox1;

               theta = E->sx[m][1][node];
               phi = E->sx[m][2][node];
               r = E->sx[m][3][node];

               l = E->mat[m][el];
               tempa = E->viscosity.N0[l-1];

               if(r >= 0.98) {
                    for(jj=1;jj<=vpts;jj++) {
                    	temp2 = 0.1 + (EEta[m][(el-1)*vpts+jj]-0.1)*(1.0-cos(pow(tf_dist/0.99,5)*3.1415926/2.0)); // + (E->viscosity.N0[1]-0.1)*(1.0-cos(pow((1.0-r)/0.02,3)*1.57));
                        if(EEta[m][(el-1)*vpts+jj]>temp2) {
                            EEta[m][(el-1)*vpts+jj] = temp2;
			}
		    }
               }
             } //end of i
           }
        } //end of j

  return;
}


/* Extra shallow viscosity filter. The two full-depth nodal transfers are
 * unchanged. This stencil reads one immutable snapshot, including face
 * neighbours across MPI partitions. Faces are x-/+, y-/+, z-/+ (z radial).
 * Only a physical boundary repeats the local value. */
static void viscosity_faces(struct All_variables *E, int m, const float *src,
                            float *face[7], float *send)
{
    const int nx=E->lmesh.elx, ny=E->lmesh.ely, nz=E->lmesh.elz;
    const int lev=E->mesh.levmax, cap=E->sphere.capid[m]-1;
    const int lx=E->parallel.me_loc[1], ly=E->parallel.me_loc[2];
    const int n[7]={0,ny*nz,ny*nz,nx*nz,nx*nz,nx*ny,nx*ny};
    const int tag=17641;
    int f,k=0,pass=0,peer[7],turn[7]={0},q,g;
    MPI_Request req[12];

    /* Full_parallel_related.c numbers the four horizontal passes first.
     * Tangential indices increase together. At a polar x/y join, rotate
     * each ring of four Gauss points to the receiving cap's coordinates. */
    if(E->sphere.caps==12) {
        for(f=1;f<=4;f++) peer[f]=E->parallel.PROCESSOR[lev][m].pass[f];
        for(f=5;f<=6;f++)
            peer[f]=E->parallel.NUM_PASSz[lev].bound[f] ?
                E->parallel.PROCESSORz[lev].pass[++pass] : MPI_PROC_NULL;
        if(cap%3==0 && lx==0) turn[1]=3;
        if(cap%3==2 && lx==E->parallel.nprocx-1) turn[2]=3;
        if(cap%3==0 && ly==0) turn[3]=1;
        if(cap%3==2 && ly==E->parallel.nprocy-1) turn[4]=1;
    } else {
        /* Regional passes omit physical faces. */
        for(f=1;f<=6;f++)
            peer[f]=E->parallel.NUM_PASS[lev][m].bound[f] ?
                E->parallel.PROCESSOR[lev][m].pass[++pass] : MPI_PROC_NULL;
    }

    for(f=1;f<=6;f++) {
        if(peer[f]==MPI_PROC_NULL) continue;
        /* Face order: z outside tangent on sides, y outside x on ends. */
        for(q=0;q<n[f];q++) {
            int e;
            if(f<=2) e=((q%ny)*nx+(f==1?0:nx-1))*nz+q/ny;
            else if(f<=4) e=((f==3?0:ny-1)*nx+q%nx)*nz+q/nx;
            else e=q*nz+(f==5?0:nz-1);
            memcpy(send+8*q,src+8*e,8*sizeof(float));
        }
        /* Each face peer is distinct in the full and regional topologies. */
        MPI_Irecv(face[f],8*n[f],MPI_FLOAT,peer[f],tag,E->parallel.world,&req[k++]);
        MPI_Isend(send,8*n[f],MPI_FLOAT,peer[f],tag,E->parallel.world,&req[k++]);
        send+=8*n[f];
    }
    if(k) MPI_Waitall(k,req,MPI_STATUSES_IGNORE);
    for(f=1;f<=6;f++) {
        if(peer[f]==MPI_PROC_NULL) face[f]=NULL;
        else if(turn[f]) for(q=0;q<8*n[f];q+=4) {
            float ring[4];
            memcpy(ring,face[f]+q,sizeof(ring));
            for(g=0;g<4;g++) face[f][q+g]=ring[(g+turn[f])%4];
        }
    }
}

void viscosity_filter(struct All_variables *E, float **EEta)
{
    const int nx=E->lmesh.elx, ny=E->lmesh.ely, nz=E->lmesh.elz;
    const size_t cells=(size_t)nx*ny*nz, faces=2*((size_t)nx*ny+(size_t)nx*nz+(size_t)ny*nz);
    float *src=malloc(8*(cells+2*faces)*sizeof(float));
    int m,x,y,z,g;
    if(!src) {myerror(E,"Unable to allocate viscosity stencil"); return;}
    for(m=1;m<=E->sphere.caps_per_proc;m++) {
        float *face[7];
        memcpy(src,EEta[m]+1,8*cells*sizeof(float));
        face[1]=src+8*cells;
        face[2]=face[1]+8*ny*nz;
        face[3]=face[2]+8*ny*nz;
        face[4]=face[3]+8*nx*nz;
        face[5]=face[4]+8*nx*nz;
        face[6]=face[5]+8*nx*ny;
        viscosity_faces(E,m,src,face,src+8*(cells+faces));
        for(y=0;y<ny;y++) for(x=0;x<nx;x++) for(z=0;z<nz;z++) {
            const int e=(y*nx+x)*nz+z, el=e+1;
            const int bottom=E->ien[m][el].node[1], top=E->ien[m][el].node[5];
            const float *v=src+8*e,*left,*right,*front,*back,*below,*above;
            /* sx is indexed by node, never by an adjacent element ID. */
            if(0.5*(E->sx[m][3][bottom]+E->sx[m][3][top])<=0.93565) continue;
            left =x>0    ? v-8*nz    : (face[1]?face[1]+8*(z*ny+y):v);
            right=x+1<nx ? v+8*nz    : (face[2]?face[2]+8*(z*ny+y):v);
            front=y>0    ? v-8*nx*nz : (face[3]?face[3]+8*(z*nx+x):v);
            back =y+1<ny ? v+8*nx*nz : (face[4]?face[4]+8*(z*nx+x):v);
            below=z>0    ? v-8       : (face[5]?face[5]+8*(y*nx+x):v);
            above=z+1<nz ? v+8       : (face[6]?face[6]+8*(y*nx+x):v);
            for(g=0;g<8;g++) {
                double mean=((double)below[g]+above[g]+left[g]+right[g]+front[g]+back[g])/6.;
                EEta[m][8*e+1+g]=(float)sqrt(v[g]*mean);
            }
        }
    }
    free(src);
}


static void record_tracer_visc(E,oldEEta)
      struct All_variables *E;
      float **oldEEta;
{
   int m,e,kk,jj;
   float visc_tracer,theta,phi,rad;
   double weight[9],visc_el[9];

   const int vpts = vpoints[E->mesh.nsd];

   if(E->parallel.me==0)
     fprintf(stderr, "starting record_tracer_visc\n");

   for(m=1;m<=E->sphere.caps_per_proc;m++)  {
      for(kk=1;kk<=E->trace.ntracers[m];kk++) { /* loop through all tracers in serial */
          /* find the corresponding element of each tracer */
          e = E->trace.ielement[m][kk];   

          if(e > 0) {
             theta=E->trace.basicq[m][0][kk];
             phi=E->trace.basicq[m][1][kk];
             rad=E->trace.basicq[m][2][kk];

             /* get shape functions at (theta, phi, rad) */
             get_shape_functions(E, weight, e, theta, phi, rad);
  
             /* calculate the viscosity at the position of tracer */
             visc_tracer = 0.0;
             for(jj=1;jj<=vpts;jj++) {
                //fprintf(E->fp,"kk=%d, e=%d, EEta[%d]=%f\n",kk,e,jj,EEta[m][(e-1)*vpts+jj]);
                visc_tracer += oldEEta[m][(e-1)*vpts+jj]*weight[jj];
             }

	     //if(E->parallel.me==0)
	     //fprintf(stderr, "visc_tracer = %f\n",visc_tracer);

             /* assign this element's viscosity as the 2nd extra property of tracer */
             E->trace.extraq[m][1][kk] = visc_tracer;

	     //fprintf(stderr, "record: tracer_visc = %f\n",E->trace.extraq[m][1][kk]);

          } /* end of if statement*/
      } /* end of kk loop */
   } /* end of m loop */

   return;
}



static void read_tracer_visc(E,EEta)
      struct All_variables *E;
      float **EEta;
{
   int m,e,kk,jj;
   float visc_mean;

   const int vpts = vpoints[E->mesh.nsd];
   const int nel = E->lmesh.nel;
 
   int el_count[nel];
   float visc_count[nel];



   /* set counter and temperary viscosity array to zero */
   for(m=1;m<=E->sphere.caps_per_proc;m++)
     for(e=1;e<=nel;e++) {
        el_count[e] = 0;   
        visc_count[e] = 0.0;
     }

   /* read in tracer viscosity */
   for(m=1;m<=E->sphere.caps_per_proc;m++) {
      for(kk=1;kk<=E->trace.ntracers[m];kk++) { /* loop through all tracers in serial */
          /* find the corresponding element of each tracer */
          e = E->trace.ielement[m][kk];
	  visc_mean = E->trace.extraq[m][1][kk];

          el_count[e] += 1;
          visc_count[e] += visc_mean;

      } /* end of kk loop */
   }

   /* set average elemental viscosity */
   for(m=1;m<=E->sphere.caps_per_proc;m++)  
      for(e=1;e<=nel;e++) {
            visc_mean = visc_count[e] / el_count[e];
            for(jj=1;jj<=vpts;jj++) {
               EEta[m][(e-1)*vpts+jj] *= visc_mean;
            } /* end of jj loop */
      } /* end of e statement */

   return;
}

static void read_tracer_visc22(E,oldEEta,oldVI)
      struct All_variables *E;
      float **oldEEta,**oldVI;
{
   int m,e,kk,jj,j;
   float visc_mean;

   const int vpts = vpoints[E->mesh.nsd];
   const int nel = E->lmesh.nel;
   const int ends=enodes[E->mesh.nsd];
   const int lev=E->mesh.levmax;

   int el_count[nel];
   float visc_count[nel];

   void visc_from_nodes_to_gint();

   /* set counter and temperary viscosity array to zero */
   for(m=1;m<=E->sphere.caps_per_proc;m++)
     for(e=1;e<=nel;e++) {
        el_count[e] = 0;
        visc_count[e] = 0.0;
        for(j=1;j<=ends;j++)
             oldVI[m][E->IEN[lev][m][e].node[j]] = 0.0;
     }

   /* read in tracer viscosity */
   for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(kk=1;kk<=E->trace.ntracers[m];kk++) { /* loop through all tracers in serial */
          /* find the corresponding element of each tracer */
          e = E->trace.ielement[m][kk];
          visc_mean = E->trace.extraq[m][1][kk];
          if(e > 0) { /* if element is within this cap */
            el_count[e] += 1;
            visc_count[e] += visc_mean;
          } /* end of e loop */
      } /* end of kk loop */

   /* set average elemental viscosity */
   for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(e=1;e<=nel;e++)
         if(el_count[e]>0) {
            visc_mean = visc_count[e] / el_count[e];
            for(j=1;j<=ends;j++) {
               if(oldVI[m][E->IEN[lev][m][e].node[j]] == 0.0)
                  oldVI[m][E->IEN[lev][m][e].node[j]] = visc_mean;
               /*else
                  oldVI[m][E->IEN[lev][m][e].node[j]] = 
                    //pow((oldVI[m][E->IEN[lev][m][e].node[j]]*visc_mean),0.5);
                    (oldVI[m][E->IEN[lev][m][e].node[j]] + visc_mean)/2.0; */
         } /* end of j loop */
      } /* end of if statement */
 
   visc_from_nodes_to_gint(E,oldVI,oldEEta,E->mesh.levmax);

   return;
}



float theta_locater(PB,n,theta)
    float **PB,theta;
    int n;
{
    int flag,flag1,i;
    float temp1,fi;

    flag = 0;
    flag1 = 0;
    fi = 100.0;

    temp1 = 0.3;
    for(i=1;i<n;i++)
        if(fabs(PB[1][i]-theta)<=temp1) {
            flag = i;
            temp1 = fabs(PB[1][i]-theta);
        }

    temp1 = 0.3;
    for(i=1;i<n;i++)
        if(fabs(PB[1][i]-theta)<=temp1 && i!=flag) {
           flag1 = i;
           temp1 = fabs(PB[1][i]-theta);
        }

     if(flag) {
        if(flag1 && (PB[1][flag1]-PB[1][flag]))
            fi = PB[2][flag]+(PB[2][flag1]-PB[2][flag])*(theta-PB[1][flag])/(PB[1][flag1]-PB[1][flag])+2*3.1415926;
        else
            fi = PB[2][flag]+2*3.1415926;
     }
     else
        if(flag1) fi = PB[2][flag1]+2*3.1415926;

    return(fi);
}


static void get_shape_functions(struct All_variables *E,
                                double w[9], int nelem,
                                double theta, double phi, double rad)
{
    int e, i, j, k;
    int elx, ely, elz;
    double tr_dx, tr_dy, tr_dz;
    double dx, dy, dz;
    double volume;

    elx = E->lmesh.elx;
    ely = E->lmesh.ely;
    elz = E->lmesh.elz;

    e = nelem - 1;
    k = e % elz;
    i = (e / elz) % elx;
    j = e / (elz*elx);


   /*** comment by Tan2 1/25/2005
        Find the element that contains the tracer.
 
        node(i)     tracer              node(i+1)
          |           *                    |
          <----------->
              tr_dx

          <-------------------------------->
                         dx
    ***/

    tr_dx = theta - E->trace.x_space[i];
    dx = E->trace.x_space[i+1] - E->trace.x_space[i];

    tr_dy = phi - E->trace.y_space[j];
    dy = E->trace.y_space[j+1] - E->trace.y_space[j];

    tr_dz = rad - E->trace.z_space[k];
    dz = E->trace.z_space[k+1] - E->trace.z_space[k];

    /* compute volumetric weighting functions */
    volume = dx*dz*dy;

    w[1] = (dx-tr_dx) * (dy-tr_dy) * (dz-tr_dz) / volume;
    w[2] = tr_dx      * (dy-tr_dy) * (dz-tr_dz) / volume;
    w[3] = tr_dx      * tr_dy      * (dz-tr_dz) / volume;
    w[4] = (dx-tr_dx) * tr_dy      * (dz-tr_dz) / volume;
    w[5] = (dx-tr_dx) * (dy-tr_dy) * tr_dz      / volume;
    w[6] = tr_dx      * (dy-tr_dy) * tr_dz      / volume;
    w[7] = tr_dx      * tr_dy      * tr_dz      / volume;
    w[8] = (dx-tr_dx) * tr_dy      * tr_dz      / volume;


    return;
}

void find_trench_location(struct All_variables *E)
{
  float temp1,temp2,fi_1,fi_2,fi,*PB1[4],*PB2[4];
  float theta,phi,lat_max,lat_max1,lat_max2,lat_min,lat_min1,lat_min2,age,age1,age2;
  float tt1,tt2,ttt1,ttt2,v_trench;
  int m,j,nno,node,nox,noz,noy,gnox,gnoy,gnoz,nodeg,ii,i,k,nnn,ttt,intage;
  char pb_1[255],pb_2[255];
  FILE *fp1,*fp2;
  float find_age_in_MY();
  const int dims=E->mesh.nsd;

  float theta_locater();

  nno=E->lmesh.nno;
  gnox=E->mesh.nox;
  gnoy=E->mesh.noy;
  gnoz=E->mesh.noz;
  nox=E->lmesh.nox;
  noy=E->lmesh.noy;
  noz=E->lmesh.noz;

  age=find_age_in_MY(E);
  intage = age;
  age1=1.0*intage;
  age2=age1+1.0;

  if(E->sphere.caps == 1) {
     sprintf(pb_1,"/home1/01523/lijun/work/jobs/BC_files/Nam_subduct/subduction_sL.%0.0f.xy",age1);
     sprintf(pb_2,"/home1/01523/lijun/work/jobs/BC_files/Nam_subduct/subduction_sL.%0.0f.xy",age2);
  }

  /* define the maximum array length */
  nnn=150;
  ttt=150;
  for(i=1;i<=dims;i++) {
      PB1[i]=(float*) malloc ((nnn+1)*sizeof(float));
      PB2[i]=(float*) malloc ((nnn+1)*sizeof(float));
  }
 
  /* read in the plate boundary locations */
  fp1=fopen(pb_1,"r");
  fp2=fopen(pb_2,"r");
  if (fp1==NULL){
	fprintf(E->fp,"(Problem_related #4) Cannot open %s\n",pb_1);
        exit(8);
  }
  for(j=1;j<=nnn;j++)   {
      if(j<=ttt) {
         fscanf(fp1,"%f %f",&(tt1),&(tt2));
         fscanf(fp2,"%f %f",&(ttt1),&(ttt2));
         if(tt1) {
            PB1[1][j] = tt1;
            PB1[2][j] = tt2;
            tt1 = -10000.0;
         }
         if(ttt1) {
            PB2[1][j] = ttt1;
            PB2[2][j] = ttt2;
            ttt1 = -10000.0;
         }
      } /* end of if(j) */
  } /* end of for (j) */
  fclose(fp1);
  fclose(fp2);

  /* find the max/min latitude of plate boundary */
  lat_max1 = 0.0;
  lat_min1 = 3.14159;
  for(i=1;i<nnn;i++) {
      if(fabs(PB1[1][i])<4.0 && PB1[1][i]>=lat_max1)
         lat_max1 = PB1[1][i];
      if(fabs(PB1[1][i])<4.0 && PB1[1][i]<=lat_min1)
         lat_min1 = PB1[1][i];
  }
  lat_max2 = 0.0;
  lat_min2 = 3.14159;
  for(i=1;i<nnn;i++) {
      if(fabs(PB2[1][i])<4.0 && PB2[1][i]>=lat_max2)
         lat_max2 = PB2[1][i];
      if(fabs(PB2[1][i])<4.0 && PB2[1][i]<=lat_min2)
         lat_min2 = PB2[1][i];
  }
  lat_max = lat_max1 + (lat_max2-lat_max1)*(age-age1)/(age2-age1);
  lat_min = lat_min1 + (lat_min2-lat_min1)*(age-age1)/(age2-age1);
  /*fprintf(E->fp,"lat_max=%f, lat_min=%f\n",lat_max,lat_min);*/

  for(j=1;j<=E->sphere.caps_per_proc;j++)
      for(i=1;i<=noy;i++)
        for(m=1;m<=nox;m++)
          for(k=1;k<=noz;k++)  {
            nodeg=E->lmesh.nxs-1+m+(E->lmesh.nys+i-2)*gnox;
            node=k+(m-1)*noz+(i-1)*nox*noz;
            theta = E->sx[j][1][node];
            phi = E->sx[j][2][node];

            /* locate the current longitude of the trench */
            fi = fi_1 = fi_2 = 0.0;
            fi_1 = theta_locater(PB1,nnn,E->sx[j][1][node]);
            fi_2 = theta_locater(PB2,nnn,E->sx[j][1][node]);
            fi = fi_1 + (fi_2-fi_1)*(age-age1)/(age2-age1);
            E->long_t[j][node] = fi;

            /* calculate trench velocity */
            v_trench = -100000.0*E->data.scalev;
            temp1 = fi_1-fi_2;
            temp2 = sin(temp1)*sin(theta);
            if(theta<=lat_max+0.05 && theta>=lat_min-0.05 && fabs(phi-fi)<0.15) {
               v_trench = 1.0*637.1*temp2*E->data.scalev;
               /* update back-arc surface velocity */
               if(E->age_t[nodeg]==0.0/E->data.scalet && fabs(v_trench/E->data.scalev)<20) {
                  if(fabs(v_trench)>fabs(E->sphere.cap[j].VB[2][node])) {
                     temp1 = E->sphere.cap[j].VB[2][node];
                     temp2 = temp1 + (v_trench-temp1)*cos((phi-fi)/0.15*1.57);
                     E->sphere.cap[j].VB[2][node] = temp2;
                  }
               }
            }

         } /* end of k loop */

   return;
}


void weak_slab_hinge_wedge(E,EEta)
	struct All_variables *E;
	float **EEta;

{
    int    m,e,i,j,k,ii,jj,node,nodeg,surf,wedge,flag,jjj,fault,mark;
    int    bd_i,bd_j,bd_k,nox,noy,noz;
    float  phi,rad,age,dip,dist1,dist2;
    float  width,height,wide_wdg,d_wdg,temp1,temp2,tt1,tt2,tt3,visc;
    const int oc=1,obc=2,ol=3,opl=4,oecl=5,weakarc=6,cuc=7,clc=8,cul=9,cml=10,cll=11,cratuc=12,cratlc=13,cratul=14,cratml=15,cratll=16,cecl=17,chem=18;

    const int vpts = vpoints[E->mesh.nsd];
    const int nel = E->lmesh.nel;

    surf = 1;
    fault = 0;
    wedge = 0;

    if(E->monitor.solution_cycles>200) surf=0;

    nox=E->lmesh.nox;
    noy=E->lmesh.noy;
    noz=E->lmesh.noz;

    width = 0.06; 
    height = 0.015;
    dip = 7.0;
    wide_wdg = 0.15;
    d_wdg = 0.975;

    for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(i=1;i<=noy;i++)
        for(j=1;j<=nox;j++) {
	  flag = 0;
          for(k=noz;k>=1;k--)  {
            if(k == 1)
                  bd_k = 0;
            else
                  bd_k = 1;
            if(j == 1)
                  bd_j = 1;
            else
                  bd_j = 2;
            if(i == 1)
                  bd_i = 1;
            else
                  bd_i = 2;

            e = (k-bd_k) + (j-bd_j)*(noz-1) + (i-bd_i)*(noz-1)*(nox-1);
            nodeg=E->lmesh.nxs-1 + j +(E->lmesh.nys+i-2)*E->mesh.nox;
            node=k+(j-1)*noz+(i-1)*nox*noz;
            phi = E->sx[m][2][node];
	    rad = E->sx[m][3][node];
	    age = E->age_t[nodeg]*E->data.scalet;
            dist1 = E->flag_depth2[nodeg]*1000.0/6371.0;
	    dist2 = fabs(E->flag_depth2[nodeg])*1000.0/6371.0;

	    for(jj=1;jj<=vpts;jj++) {

	      /* add a weak surface above subduction zone */
	      if(surf && dist2<width && rad>(1.0-height)) {
		 tt1=-dist1-0.0-dip*(1-rad);
		 if(tt1>-width && tt1<width/4.0 && dist1>-0.02) {
                   tt2 = 0.01+(1.0-(1*cos((pow(tt1/width,3)*1.57))));
		   visc = EEta[m][(e-1)*vpts+jj];
		   //if(visc>tt2) 
		   EEta[m][(e-1)*vpts+jj] = tt2;
		 }
	      } /* end of weak surface */

             if(fault && dist1<-0.01 && dist2<0.04 && rad>0.988) {
                tt1 = rad-(0.988+0.02*(sin((dist1+0.01)/0.03*1.57)+1)/2.0);
                if(tt1>-0.0 && tt1<0.02) {
                   tt2 = 0.01+10*(1.0-(cos((pow(tt1/0.02,3)*1.57))));
                   EEta[m][(e-1)*vpts+jj] = tt2;
                }
             }

	      /* add a weak mantle wedge above slab */
	      if(wedge && dist1>-wide_wdg && rad>d_wdg && dist2<0.7) {
		 if(-dist1+0.03-(1.0-rad)>0.0) {
                     if(E->T[m][node]>=0.7*E->control.lith_age_mantle_temp && flag==0) {
			 temp1 = (1.0-E->T[m][node]/E->control.lith_age_mantle_temp)*EEta[m][(e-1)*vpts+jj];
                         temp1 += (EEta[m][(e-1)*vpts+jj]-temp1)*cos(pow((rad-d_wdg)/(1.0-d_wdg),0.2)*1.57);
                         if(-dist1>wide_wdg*3/4.0)
                             temp1 += (EEta[m][(e-1)*vpts+jj]-temp1)*cos(pow((wide_wdg-(-dist1))/(wide_wdg/4.0),1)*1.57);
                         if(temp1 < 0.01)
                             temp1 = 0.01;
			 if (temp1<EEta[m][(e-1)*vpts+jj])
                         EEta[m][(e-1)*vpts+jj] = temp1;
                      }
                      if(E->T[m][node]<0.7*E->control.lith_age_mantle_temp)
                           flag = 1;
                  } /*end of if(phi) statement */
	      } /* end of mantle wedge */

	      /* add a weak layer atop slab below continents*/
              /*if(flag<=2*vpts && age>380.0 && dist2>0.02 && E->monitor.solution_cycles>20) {
                 if(E->T[m][node]<=0.95*E->control.lith_age_mantle_temp && E->T[m][node]>=0.6*E->control.lith_age_mantle_temp && rad>0.95) {
                    mark=0;
                    for(ii=cuc;ii<=cratll;ii++)
                        if(E->trace.ntracer_flavor[m][ii][e]>0.0) {
                            mark=1;
                            break;
                        }
                    if(mark==0 && rad<0.985) {
                        EEta[m][(e-1)*vpts+jj] *= 0.001;
                        if(k<noz) EEta[m][(e)*vpts+jj] *= 0.01;
                        if(k<noz-1) EEta[m][(e+1)*vpts+jj] *= 0.1;
                        flag += 1;
                    }
                 }
              }*/ /* end of weak layer*/

              /* add a weak layer atop slab at greater depth below oceans */
              /*if(flag<=2*vpts && age<195.0 && dist1>=0.02 && E->monitor.solution_cycles>20) {
                 if(E->T[m][node]<=0.95*E->control.lith_age_mantle_temp && E->T[m][node]>=0.6*E->control.lith_age_mantle_temp && rad>=0.95) {
                    mark=0;
                    for(ii=cuc;ii<=cratll;ii++)
                        if(E->trace.ntracer_flavor[m][ii][e]>0.0) {
                            mark=1;
                            break;
                        }
                    if(mark==0 && rad<0.985) {
                        EEta[m][(e-1)*vpts+jj] *= 0.001;
                        if(k<noz) EEta[m][(e)*vpts+jj] *= 0.01;
                        if(k<noz-1) EEta[m][(e+1)*vpts+jj] *= 0.1;
                        flag += 1;
                    }
                 }
              }*/ /* end of weak layer*/

	    } /* end of jj loop */
	} /* end of k loop */
      } /* end of j loop */

  return;
}


void apply_smooth_viscbc(E,EEta)
    struct All_variables *E;
    float **EEta;

{
   int m,i,l,jj,node;
   float temp,temp1,temp2,theta,phi,rad,gap,ramp;
   const int vpts = vpoints[E->mesh.nsd];

   gap = 0.1;
   ramp = 0.05;

   for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(i=1;i<=E->lmesh.nel;i++) {

        node = E->ien[m][i].node[1];
        theta = E->sx[m][1][node];
        phi = E->sx[m][2][node];
        rad = E->sx[m][3][node];
        l = E->mat[m][i];
        temp1 = E->viscosity.N0[l-1];

        if(l<3)
           temp = temp1;
        else
           temp = temp1;

        for(jj=1;jj<=vpts;jj++) {
          if(theta > E->control.theta_max-gap) {
             if(theta > E->control.theta_max-ramp) {
                temp2 = temp1 + (temp-temp1)*(cos(pow((theta-(E->control.theta_max-ramp))/ramp,3)*3.14159)+1)/2;
                EEta[m][(i-1)*vpts + jj] = temp2;
             }
             else {
                temp2 = temp1 + (temp-temp1)*(cos(pow((theta-(E->control.theta_max-ramp))/ramp,3)*3.14159)+1)/2;
                if(EEta[m][(i-1)*vpts + jj] > temp2)
                   EEta[m][(i-1)*vpts + jj] = temp2;
             }
          }
          if(theta < E->control.theta_min+gap) {
             if(theta < E->control.theta_min+ramp) {
                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.theta_min+ramp-theta)/ramp,3)*3.14159)+1)/2;
                EEta[m][(i-1)*vpts + jj] = temp2;
             }
             else {
                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.theta_min+ramp-theta)/ramp,3)*3.14159)+1)/2;
                if(EEta[m][(i-1)*vpts + jj] > temp2)
                   EEta[m][(i-1)*vpts + jj] = temp2;
             }
          }
          if(phi > E->control.fi_max-gap) {
             if(phi > E->control.fi_max-ramp) {
                temp2 = temp1+(temp-temp1)*(cos(pow((phi-(E->control.fi_max-ramp))/ramp,3)*3.14159)+1)/2;
                if(theta <= E->control.theta_max-0.03 && theta >= E->control.theta_min+0.03)
                   EEta[m][(i-1)*vpts + jj] = temp2;
             }
             else if(theta <= E->control.theta_max-ramp && theta >= E->control.theta_min+ramp){
                temp2 = temp1+(temp-temp1)*(cos(pow((phi-(E->control.fi_max-ramp))/ramp,3)*3.14159)+1)/2;
                if(EEta[m][(i-1)*vpts + jj] > temp2)
                   EEta[m][(i-1)*vpts + jj] = temp2;
             }
          }
          if(phi < E->control.fi_min+gap) {
             if(phi < E->control.fi_min+ramp) {
                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.fi_min+ramp-phi)/ramp,3)*3.14159)+1)/2;
                if(theta <= E->control.theta_max-0.03 && theta >= E->control.theta_min+0.03)
                   EEta[m][(i-1)*vpts + jj] = temp2;
             }
             else if(theta <= E->control.theta_max-ramp && theta >= E->control.theta_min+ramp){
                temp2 = temp1+(temp-temp1)*(cos(pow((E->control.fi_min+ramp-phi)/ramp,3)*3.14159)+1)/2;
                if(EEta[m][(i-1)*vpts + jj] > temp2)
                   EEta[m][(i-1)*vpts + jj] = temp2;
             }
          }
        } /* end of jj loop */

    } /* end of i loop */

    return;
}
