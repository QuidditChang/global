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
#if !defined(CitcomS_global_defs_h)
#define CitcomS_global_defs_h

/*
This file contains the definitions of variables which are passed as arguments
to functions across the whole filespace of CITCOM.
#include this file everywhere !
*/

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include "mpi.h"

#ifdef USE_GGRD
#include "hc.h"
#endif


#ifdef USE_HDF5
#include "hdf5.h"
#endif

#ifdef __cplusplus

extern "C" {

#else




/* Macros */
#define max(A,B) (((A) > (B)) ? (A) : (B))
#define min(A,B) (((A) < (B)) ? (A) : (B))
#define SWAP(a,b) {temp=(a);(a)=(b);(b)=temp;}

#endif


#define LIDN 0x1
#define VBX 0x2
#define VBZ 0x4
#define VBY 0x8
#define TBX 0x10
#define TBZ 0x20
#define TBY 0x40
#define TZEDGE 0x80
#define TXEDGE 0x100
#define TYEDGE 0x200
#define VXEDGE 0x400
#define VZEDGE 0x800
#define VYEDGE 0x1000
#define INTX 0x2000
#define INTZ 0x4000
#define INTY 0x8000
#define SBX 0x10000
#define SBZ 0x20000
#define SBY 0x40000
#define FBX 0x80000
#define FBZ 0x100000
#define FBY 0x200000

#define OFFSIDE 0x400000
#define PMARGINS 0x800000
#define SSLAB 0x400000

#define SKIP 0x1000000
#define SKIPS 0x2000000
#define SKIPID 0x4000000
#define ZEROID 0x8000000


#ifndef COMPRESS_BINARY
#define COMPRESS_BINARY "/usr/bin/compress"
#endif

#define MAX_LEVELS 12   /* max. number of multigrid levels */
#define NCS      14   /* max. number of sphere caps */
/* Keep the public phase_* vectors at three entries. pPv has scalar inputs. */
#define LEGACY_PHASE_TRANSITIONS 3
#define pPv_PHASE_INDEX LEGACY_PHASE_TRANSITIONS
#define PHASE_TRANSITIONS (LEGACY_PHASE_TRANSITIONS + 1)

typedef float higher_precision;  /* matrix coeffs etc */
typedef double higher_precision1; /* intermediate calculations for finding above coeffs */


/* Common structures */

struct Phase_transition {
    float depth;
    float density_jump;
    float entropy_jump;
    float Ra;
    float clapeyron;
    float transT;
    float inv_width;
};

struct Bdry {
  int nel;
  int *element[NCS];
  int *normal[NCS][4];
  double *det[NCS][7][5];
};


struct SBC {
  /* stress (traction) boundary conditions */
  int *node[NCS];
  double *SB[NCS][7][4];
};


struct Shape_function_dA  {
  double vpt[8+1];
  double ppt[1+1]; };

struct Shape_function1_dA  {
  double vpt[6*4];
  double ppt[6*1]; };

struct Shape_function_side_dA  {
  double vpt[4];
  double ppt[1]; };

struct Shape_function1 	{
    double vpt[4*4];  /* node & gauss pt */
    double ppt[4*1];  };

struct Shape_function 	{
    double vpt[8*8];  /* node & gauss pt */
    double ppt[8*1];  };

struct Shape_function_dx 	{
    double vpt[3*8*8]; /* dirn & node & gauss pt */
    double ppt[3*8*1];  };

struct Shape_function1_dx 	{
    double vpt[2*4*4]; /* dirn & node & gauss pt */
    double ppt[2*4*1];  };

struct CC 	{
    double vpt[3*3*8*8];
    double ppt[3*3*8*1]; }; /* dirn & node & gauss pt */

struct CCX 	{
    double vpt[3*3*2*8*8];
    double ppt[3*3*2*8*1]; }; /* dirn & node & gauss pt */

struct EG {
    higher_precision g[24][1]; };

struct EC {
    higher_precision c[24][1]; };

struct EK {
    double k[24*24]; };

struct COORD {
    float centre[4];
    float size[4];
    float area;   } ;

struct SUBEL {
    int sub[9];   };

struct ID  {
    int doff[4];	}; /* can  be 1 or 2 or 3 */

struct IEN {
    int node[9];	};

struct FNODE {
    float node[9];	};

struct SIEN {
    int node[5];	};

struct BOUND  {
    int bound[8];	};

struct PASS  {
    int pass[27];	};

struct Parallel {
    MPI_Comm world;
    MPI_Comm horizontal_comm;
    MPI_Comm vertical_comm;

    int me;
    int nproc;
    int nprocx;
    int nprocz;
    int nprocy;
    int nprocxy;
    int nproczy;
    int nprocxz;

    int total_surf_proc;
    int ****loc2proc_map;


    int redundant[MAX_LEVELS];
    int idb;
    int me_loc[4];
    int num_b;
    int Skip_neq[MAX_LEVELS][NCS];
    int *Skip_id[MAX_LEVELS][NCS];

    int TNUM_PASS[MAX_LEVELS][NCS];
    struct BOUND *NODE[MAX_LEVELS][NCS];
    struct BOUND NUM_NNO[MAX_LEVELS][NCS];
    struct BOUND NUM_PASS[MAX_LEVELS][NCS];
    struct PASS NUM_NEQ[MAX_LEVELS][NCS];
    struct PASS NUM_NODE[MAX_LEVELS][NCS];
    struct PASS PROCESSOR[MAX_LEVELS][NCS];
    struct PASS *EXCHANGE_ID[MAX_LEVELS][NCS];
    struct PASS *EXCHANGE_NODE[MAX_LEVELS][NCS];

    int TNUM_PASSz[MAX_LEVELS];
    struct BOUND NUM_PASSz[MAX_LEVELS];
    struct PASS PROCESSORz[MAX_LEVELS];
    struct PASS NUM_NEQz[MAX_LEVELS];
    struct PASS NUM_NODEz[MAX_LEVELS];

    int sTNUM_PASS[MAX_LEVELS][NCS];
    struct PASS NUM_sNODE[MAX_LEVELS][NCS];
    struct PASS sPROCESSOR[MAX_LEVELS][NCS];
    struct PASS *EXCHANGE_sNODE[MAX_LEVELS][NCS];
    };

struct CAP    {
    double theta[5];
    double fi   [5];
    float *TB[4];
    float *VB[4];
    float *V[4];
    float *Vprev[4];
    };

struct SPHERE   {
  int caps;
  int caps_per_proc;
  int capid[NCS];
  int max_connections;
  int *hindex[100];
  int hindice;
  float *harm_geoid[2];
  float *harm_geoid_from_bncy[2];
  float *harm_geoid_from_tpgt[2];
  float *harm_geoid_from_tpgb[2];

  double **tablesplm[NCS];
  double **tablescosf[NCS];
  double **tablessinf[NCS];

  double area[NCS];
  double angle[NCS][5];
  double *area1[MAX_LEVELS][NCS];
  double *angle1[MAX_LEVELS][NCS][5];

  double dircos[4][4];
  double *R[MAX_LEVELS];
  double *gr;
  double ro,ri;
  struct CAP cap[NCS];

};


struct MESH_DATA {/* general information concerning the fe mesh */
    int nsd;        /* Spatial extent 1,2,3d*/
    int dof;        /* degrees of freedom per node */
    int levmax;
    int levmin;
    int gridmax;
    int gridmin;
    int levels;
    int mgunitx;
    int mgunitz;
    int mgunity;
    int NEQ[MAX_LEVELS];
    int NNO[MAX_LEVELS];
    int NNOV[MAX_LEVELS];
    int NPNO[MAX_LEVELS];
    int NEL[MAX_LEVELS];
    int NOX[MAX_LEVELS];
    int NOZ[MAX_LEVELS];
    int NOY[MAX_LEVELS];
    int ELX[MAX_LEVELS];
    int ELZ[MAX_LEVELS];
    int ELY[MAX_LEVELS];
    int SNEL[MAX_LEVELS];
    int neq;
    int nno;
    int nnov;
    int npno;
    int nel;
    int snel;
    int elx;
    int elz;
    int ely;
    int nox;
    int noz;
    int noy;
    int exs;
    int ezs;
    int eys;
    int nxs;
    int nzs;
    int nys;
    int EXS[MAX_LEVELS];
    int EYS[MAX_LEVELS];
    int EZS[MAX_LEVELS];
    int NXS[MAX_LEVELS];
    int NYS[MAX_LEVELS];
    int NZS[MAX_LEVELS];
    int nsf; /* nodes for surface observables */
    int toptbc;
    int bottbc;
    int topvbc;
    int botvbc;
    int sidevbc;


    int periodic_x;
    int periodic_y;
    float layer[4];			/* dimensionless dimensions */
    double volume;
    int matrix_size[MAX_LEVELS];

} ;

struct HAVE {    /* horizontal averages */
    float *T;
    float *Vi;
    float *Rho;
    float *f;
    float *F;
    float *vrms;
    float *V[4];
    float **C;
};

struct SLICE {    /* horizontally sliced data, including topography */
    float *tpg[NCS];
    float *tpgb[NCS];
    float *q_surf[NCS];
    float *q_botm[NCS];
    double *q_surf_CBF[NCS];   /* surface heat flux via Appendix C Q1 GLL CBF */
    double *q_botm_CBF[NCS];   /* bottom/CMB heat flux via Appendix C Q1 GLL CBF */
    float *divg[NCS];
    float *vort[NCS];
    float *freesurf[NCS];
  };


struct MONITOR {
    int solution_cycles;
    int solution_cycles_init;

    int stop_topo_loop;
    int topo_loop;

    float  elapsed_time;
    float  incompressibility;
    float  vdotv;
    double cpu_time_at_start;
    double cpu_time_at_last_cycle;

    float  T_interior;
    float  T_maxvaried;

  float T_interior_max_for_exit;

};

struct CONTROL {
    int PID;

    char data_prefix[50];
    char data_prefix_old[50];

    char data_dir[150];
    char data_dir_old[150];

    char data_file[200];
    char old_P_file[200];

    char PROBLEM_TYPE[20]; /* one of ... */
    int CONVECTION;
    int stokes;
    int restart;
    int post_p;
    int post_topo;

    char GEOMETRY[20]; /* one of ... */
    int CART2D;
    int CART2pt5D;
    int CART3D;
    int AXI;

    char SOLVER_TYPE[20]; /* one of ... */
    int DIRECT;
    int CONJ_GRAD;
    int NMULTIGRID;
    int EMULTIGRID;
    int DIRECTII;

    char NODE_SPACING[20]; /* turns into ... */
    int GRID_TYPE;

    int pseudo_free_surf;

    int tracer;
    int tracer_enriched;

    double theta_min, theta_max, fi_min, fi_max;
    float start_age;
    int reset_startage;
    int zero_elapsed_time;

    struct Phase_transition phase[PHASE_TRANSITIONS];
    int pPv_enabled;
    int pPv_latent_enabled;
    float pPv_k_ratio;
    float pPv_eta_ratio;

    int augmented_Lagr;
    double augmented;
    int NASSEMBLE;

    float tole_comp;

    /* PICES EBA velocity subsolve policy; default preserves the P3 repair. */
    char pices_stokes_inner_policy[32];
    double pices_stokes_inner_rtol;
    int pices_stokes_diagnostics;

    float sob_tolerance;

    /* Rayleigh # */
    float Atemp;

    /* Dissipation # */
    float disptn_number;

    /* inverse of Gruneisen parameter */
    float inv_gruneisen;

    /* Explicit approximation selectors. */
    int ala_pressure_buoyancy;
    int eba_formulation;
    char compressible_formulation[20];

    /* strict-ALA Krylov diagnostics and inexact velocity solves */
    int ala_schur_symmetry_check;
    double ala_schur_symmetry_tolerance;
    double ala_inner_accuracy_max;
    double ala_inner_accuracy_factor;
    int ala_pcg_restart_interval;
    int ala_hybrid_convergence;
    double ala_div_v_tolerance;
    double ala_update_tolerance;
    int ala_consecutive_steps;
    int ala_depth_diagnostics;
    int ala_depth_diagnostic_interval;
    int ala_depth_diagnostic_bins;
    int ala_coarse_residual_diagnostics;
    int ala_coarse_residual_interval;
    int ala_coarse_residual_levels;
    int ala_two_level_preconditioner;
    int ala_two_level_offset;
    int ala_two_level_coarse_iterations;
    double ala_two_level_coarse_damping;
    char ala_two_level_coarse_solver[20];
    double ala_two_level_coarse_eigenvalue_min;
    double ala_two_level_coarse_eigenvalue_max;
    double ala_two_level_coarse_weight;
    char ala_two_level_velocity_solver[20];
    int ala_two_level_velocity_iterations;
    double ala_two_level_velocity_eigenvalue_min;
    double ala_two_level_velocity_eigenvalue_max;
    int ala_shallow_patch_preconditioner;
    double ala_shallow_patch_depth_km;
    double ala_shallow_patch_weight;
    double ala_shallow_patch_regularization;
    int ala_radial_line_preconditioner;

    /* surface temperature */
    float surface_temp;

    /* adiabatic temperature extrapolated to the surface */
    /* float adiabaticT0; */

    /**/
    float relative_err_accuracy;

    /**/
    int compress_iter_maxstep;

    char uzawa[20];

    float reference_conductivity; /* derived conversion ks/k0 */
    float requested_reference_conductivity; /* deprecated input compatibility */
    float kd_mantle_thickness_km;
    float kd_transition_depth_km;
    float kd_upper_prefactor;
    float kd_upper_linear;
    float kd_upper_quadratic;
    float kd_lower_prefactor;
    float kd_lower_linear;
    float kd_lower_quadratic;
    float kT_exponent;   /* Deschamps k~_T temperature exponent a (default 0 = degenerate leg) */
    double ulvz_k_W_mK;  /* fixed C21 endmember in SI, 0 inherits host */
    float kC_ratio;      /* Deschamps k~_C enriched/normal conductivity ratio R_C */
    int kC_primordial_flavor; /* tracer flavor supplying C_prim in k~_C */
    float VBXtopval;
    float VBXbotval;
    float VBYtopval;
    float VBYbotval;

    int coor;
    float coor_refine[4];
  float rrlayer[20];
  int nrlayer[20],rlayers;

    char coor_file[100];

    int lith_age;
    int lith_age_time;
    float lith_age_asml_tau_Ma; /* positive relaxation time in Myr */
    float lith_age_asml_exp; /* normalized exponential shape; 0 linear */
    int lith_age_asml_profile; /* 0 exponential/linear; 1 integrated logistic */
    float lith_age_asml_logistic_center; /* fraction of local assimilation thickness */
    float lith_age_asml_logistic_width; /* positive fraction of local thickness */
    int lith_age_asml; /* 0 legacy; 1 Tref-coupled HSC and zero-bottom taper */
    int lith_age_old_cycles;
    float lith_age_depth;
    float max_plate_age_Ma;              /* HSC effective-age cap in Ma */
    float lith_age_mantle_temp;
    float bottom_tbl_thickness;          /* H_TBL / Earth radius; 0 disables */
    float bottom_tbl_diffusivity_ratio;  /* kappa_bottom / kappa0 */

    int temperature_bound_adj;
    float depth_bound_adj;
    float width_bound_adj;

    float TBCtopval;
    float TBCbotval;

    int pg_ta_before_heat; /* opt-in TA split before Eulerian thermal solve */
    int temperature_audit; /* diagnostic stage tracing, default off */
    int qvis_mode; /* 0 off, 1 diagnose, 2 apply; EBA only */
    double qvis_cohesion_pa, qvis_friction_angle_rad;

    float Q0;
    float RH; /* Primordial/background heating ratio; default 1. */
    double rh_state[4]; /* f0, Qbackground, Qprimordial, baseline power (nd). */
    int rh_initialized;
    float Q0ER;

    int precondition;
    int keep_going;
    int v_steps_low;
    int v_steps_high;
    int v_steps_upper;
    int p_iterations;
    int mg_cycle;
    int down_heavy;
    int up_heavy;
    int verbose;

    int remove_rigid_rotation;
    int side_sbcs;
    int vbcs_file;
    int mat_control;
    double accuracy;
    double vaccuracy;
    char velocity_boundary_file[1000];
    char mat_file[1000];
    char lith_age_file[1000];
    char flag_depth_new_file[1000];
    char flag_depth_file[1000];
    char tf_file[1000];

    int total_iteration_cycles;
    int total_v_solver_calls;

    int checkpoint_frequency;
    int record_every;
    int record_all_until;

    int print_convergence;
    int sdepv_print_convergence;

};


struct REF_STATE {
    int choice;
    int has_temperature;           /* initial background geotherm is available */
    int has_beta_ala;
    int has_lithostatic_pressure;
    double *lithostatic_pressure_pa; /* optional EBA column 6, SI Pa */
    char filename[200];
    double *rho;
    double *ala_beta;              /* authoritative strict-ALA element beta */
    double *beta_ala;              /* strict-ALA nodal beta, refstate column 6 */
    double *thermal_expansivity;
    double *heat_capacity;
    double *temperature;            /* storage owner for column 3 thermodynamic Tref */
    double *Tref;                   /* semantic alias of temperature; no separate ownership */
    double temperature_cmb;         /* thermodynamic Tref at CMB, available on every rank */
    double temperature_surface;     /* thermodynamic Tref at surface, available on every rank */
    double *gamma_eff;              /* dimensionless strict-ALA Gamma_eff (column 7) */
    double *gravity;
    double *dis;                    /* legacy BA/EBA/TALA reference-state mask only */
    /*double *Tadi;*/
};


struct DATA {
    float  layer_km;
    float  radius_km;
    float   grav_acc;
    float   therm_exp;
    /* Explicit dimensional thermal reference system. */
    float   ks;                    /* conductivity-model normalization, W m^-1 K^-1 */
    float   k0;                    /* W m^-1 K^-1 */
    float   rho0;                  /* kg m^-3 */
    float   Cp0;                   /* J kg^-1 K^-1 */
    float   kappa0;                /* m^2 s^-1 = k0/(rho0*Cp0) */
    float   g0;                    /* m s^-2 */
    float   alpha0;                /* K^-1 */
    float   Ttop;                  /* dimensional temperature at T*=0, K */
    float   Tbottom;               /* dimensional temperature at T*=1, K */
    /* Legacy aliases, synchronized when input is finalized. */
    float   Cp;
    float  therm_diff;
    float  therm_cond;
    float   density;
    float  res_density;
    float  res_density_X;
    float   melt_density;
    float   density_above;
    float   density_below;
    float   gas_const;
    float   q_surf;
    float  ref_viscosity;
    float   melt_viscosity;
    float   permeability;
    float   grav_const;
    float   youngs_mod;
    float   Te;
    float   ref_temperature;
    float   Tsurf;
    float   T_sol0;
    float   delta_S;
    float   dTsol_dz;
    float   dTsol_dF;
    float   dT_dz;
    float   scalet;
    float   scalev;
    float   timedir;
};

  /* for gzdir  */
struct gzd_struc{
  int vtk_io,vtk_base_init,vtk_base_save,
    vtk_ocount;
  float *vtk_base;
  FILE *vtk_fp;

  int rnr;			/* remove net rotation? */

};

struct Output {
    char format[20];  /* ascii or hdf5 */
    char optional[1000]; /* comma-delimited list of objects to output */
    char profile_optional[1000]; /* comma-delimited depth-frequency fields */

    int llmax;  /* max degree of spherical harmonics output */

    /* size of collective buffer used by MPI-IO */
    int cb_block_size;
    int cb_buffer_size;

    /* size of data sieve buffer used by HDF5 */
    int sieve_buf_size;

    /* memory alignment used by HDF5 */
    int alignment;
    int alignment_threshold;

    /* cache for chunked dataset used by HDF5 */
    int cache_mdc_nelmts;
    int cache_rdcc_nelmts;
    int cache_rdcc_nbytes;

    int connectivity; /* whether to output connectivity */
    int stress;       /* whether to output stress */
    int pressure;     /* whether to output pressure */
    int surf;         /* whether to output surface data */
    int botm;         /* whether to output bottom data */
    int geoid;        /* whether to output geoid/topo spherial harmonics */
    int horiz_avg;    /* whether to output horizontal averaged profile */
    int tracer;       /* whether to output tracer coordinate */
    int comp_el;      /* whether to output composition at elements */
    int comp_nd;      /* whether to output composition at nodes */
    int k;            /* legacy alias for nodal k_total output */
    int kd;
    int kT;
    int kC;
    int k_total;
    int kappa_eff;
    int rho_ref;
    int Cp;
    int heating;      /* whether to output heating terms at elements */
    int profile_temperature; /* volume-weighted temperature depth histogram */
    int profile_k;           /* GP total conductivity in W/(m K) */
    int profile_viscosity_gp; /* log10 GP viscosity in Pa s */
    int profile_flags[32];   /* registry-driven depth-frequency fields */


  /* flags used by GZDIR */
  struct gzd_struc gzdir;


  int write_q_files;
  FILE *fpqt,*fpqb;		/* additional heat flux output */

  int CBF_frequency;          /* standalone CBF frequency; -1 inherits storage_spacing */
  int output_q_surf_CBF;       /* 1 = write native q_surf_CBF data */
  int output_q_botm_CBF;       /* 1 = write native q_botm_CBF data */
  int CBF_use_advection;       /* 1 = include u.gradT term in CBF */
};


struct COMPOSITION {

    int ichemical_buoyancy;
    int icompositional_rheology;

    /* if any of the above flags is true, turn this flag on */
    int on;

    int ibuoy_type;
    int ncomp;
    double *buoyancy_ratio;

    double **comp_el[13];
    double **comp_node[13];

    double *initial_bulk_composition;
    double *bulk_composition;
    double *error_fraction;

    double compositional_rheology_prefactor;
};


#ifdef USE_HDF5
#include "hdf5_related.h"
#endif
#include "tracer_defs.h"

struct PICES_STATE {
    int enabled, initialized, slot, no_diffusion, max_substeps, checkpoint, eba, p4, cbf_valid, consistent_projection, ta_before_heat;
    /* Opt-in EBA composition-volume reconstruction. The weight slot follows
     * existing Tp/motion slots and is carried by ordinary extraq migration. */
    int volume_mode, volume_slot, volume_hops, volume_iterations, volume_initialized;
    double volume_tolerance;
    double volume_baseline[25], volume_source[25]; /* replicated global accepted ledger */
    double *K, *mass, *emass, *length, *rate;
    double kappa, dt_heat, min_edge;
    double max_timestep_Ma, cfl;
    int directional_cfl; /* Use the maximum nodal sum of directional crossing rates. */
    double *cfl_edge; /* Shortest physical edge of each element; no subgrid scaling. */
    double *ekappa, *gp_capacity, *gp_k, *gp_fraction;
    double *heat_residual, *element_source;
};

struct All_variables {

#include "solver.h"
#include "convection_variables.h"
#include "viscosity_descriptions.h"
#include "advection.h"

    FILE *fp;
    FILE *fptime;
    FILE *fp_out;

#ifdef USE_HDF5
    struct HDF5_INFO hdf5;
#endif
    struct HAVE Have;
    struct MESH_DATA mesh;
    struct MESH_DATA lmesh;
    struct CONTROL control;
    struct MONITOR monitor;
    struct DATA data;
    struct SLICE slice;
    struct Parallel parallel;
    struct SPHERE sphere;
    struct Bdry boundary;
    struct SBC sbc;
    struct Output output;

    struct TRACE trace;
    struct PICES_STATE pices;

    /* for chemical convection & composition rheology */
    struct COMPOSITION composition;

    struct COORD *eco[NCS];
    struct IEN *ien[NCS];  /* global */
    struct SIEN *sien[NCS];
    struct ID *id[NCS];
    struct COORD *ECO[MAX_LEVELS][NCS];
    struct IEN *IEN[MAX_LEVELS][NCS]; /* global at each level */
    struct FNODE *TWW[MAX_LEVELS][NCS];	/* for nodal averages */
    struct ID *ID[MAX_LEVELS][NCS];
    struct SUBEL *EL[MAX_LEVELS][NCS];
    struct EG *elt_del[MAX_LEVELS][NCS];
    struct EC *elt_c[MAX_LEVELS][NCS];
    struct EK *elt_k[MAX_LEVELS][NCS];
    struct CC *cc[NCS];
    struct CCX *ccx[NCS];
    struct CC *CC[MAX_LEVELS][NCS];
    struct CCX *CCX[MAX_LEVELS][NCS];

    struct CC element_Cc;
    struct CCX element_Ccx;

    struct REF_STATE refstate;


    higher_precision *Eqn_k1[MAX_LEVELS][NCS],*Eqn_k2[MAX_LEVELS][NCS],*Eqn_k3[MAX_LEVELS][NCS];
    int *Node_map [MAX_LEVELS][NCS];
    int *Node_eqn [MAX_LEVELS][NCS];
    int *Node_k_id[MAX_LEVELS][NCS];

    double *BI[MAX_LEVELS][NCS],*BPI[MAX_LEVELS][NCS];
    double *ALA_velocity_BI[MAX_LEVELS][NCS];
    double *ALA_BPI_line_diag[MAX_LEVELS][NCS];
    double *ALA_BPI_line_lower[MAX_LEVELS][NCS];
    unsigned char *ALA_BPI_line_valid[MAX_LEVELS][NCS];

    double *rho;
    double *heating_adi[NCS];
    double *heating_adi_base[NCS];
    double *heating_phase[NCS];
    double *heating_visc[NCS];
    double *heating_visc_raw[NCS], *heating_visc_capped[NCS];
    double *heating_latent[NCS];
    double *heating_internal[NCS];
    double *heating_assim[NCS];

    double *P[NCS],*F[NCS],*H[NCS],*S[NCS],*U[NCS];
    double *T[NCS],*Tdot[NCS],*buoyancy[NCS];
    double *DataT[NCS];          /* derived initial anomaly: total T - refstate.Tref */
    double *assim_delta_T[NCS];
    /* Accepted PG thermal endpoint, before filter and the next velocity solve. */
    double *pg_cbf_residual[NCS];
    int pg_cbf_valid;
    double *u1[NCS];
    double *temp[NCS],*temp1[NCS];
    float *NP[NCS],*edot[NCS],*Mass[NCS];
    float *MASS[MAX_LEVELS][NCS];
    double *TMass[NCS];
    double *SX[MAX_LEVELS][NCS][4],*X[MAX_LEVELS][NCS][4];
    double *sx[NCS][4],*x[NCS][4];
    double *surf_det[NCS][5];
    double *SinCos[MAX_LEVELS][NCS][4];
    float *V[NCS][4],*GV[NCS][4],*GV1[NCS][4];

    float *stress[NCS];
    float *gstress[NCS];
    float *phase_B[PHASE_TRANSITIONS][NCS];
    float *phase_boundary[PHASE_TRANSITIONS][NCS];

    float *Vi[NCS],*EVi[NCS];
    float *VI[MAX_LEVELS][NCS],*EVI[MAX_LEVELS][NCS];

    /* Lijun define a time-dependent viscosity component */
    float *oldVI[MAX_LEVELS][NCS],*oldEVI[MAX_LEVELS][NCS];

    int num_zero_resid[MAX_LEVELS][NCS];
    int *zero_resid[MAX_LEVELS][NCS];
    int *surf_element[NCS],*surf_node[NCS];
    int *mat[NCS];
    float *VIP[NCS];
    unsigned int *ELEMENT[MAX_LEVELS][NCS],*NODE[MAX_LEVELS][NCS];
    unsigned int *element[NCS],*node[NCS];
    unsigned int *eqn[NCS],*EQN[MAX_LEVELS][NCS];

    float *age[NCS];	/* nodal weightings */
    float *age_t;
    float *flag_depth;
    float *flag_depth1;
    float *flag_depth2;
    float *new_flag_depth;
    float *tf_depth;
    //float *craton;
    int trench_visit_age;

    /* Lijun add */
    float *velo_1;
    float *velo_2;
    float *long_t[NCS];

    /* end of Lijun add */

    struct Shape_function1 M; /* master-element shape funtions */
    struct Shape_function1_dx Mx;
    struct Shape_function N;
    struct Shape_function NM;
    struct Shape_function_dx Nx;
    struct Shape_function1 L; /* master-element shape funtions */
    struct Shape_function1_dx Lx;
    struct Shape_function_dx NMx;

    void (* build_forcing_term)(void*);
    void (* iterative_solver)(void*);
    void (* next_buoyancy_field)(void*);
    void (* next_buoyancy_field_init)(void*);
    void (* obtain_gravity)(void*);
    void (* problem_settings)(void*);
    void (* problem_derived_values)(void*);
    void (* problem_allocate_vars)(void*);
    void (* problem_boundary_conds)(void*);
    void (* problem_update_node_positions)(void*);
    void (* problem_initial_fields)(void*);
    void (* problem_tracer_setup)(void*);
    void (* problem_tracer_output)(void*, int);
    void (* problem_update_bcs)(void*);
    void (* special_process_new_velocity)(void*);
    void (* special_process_new_buoyancy)(void*);
    void (* solve_stokes_problem)(void*);
    void (* solver_allocate_vars)(void*);
    void (* transform)(void*);

    float (* node_space_function[3])(void*);

    /* function pointer for choosing between various output routines */
    void (* problem_output)(struct All_variables *, int);

  /* the following function pointers are for exchanger */
  void (* exchange_node_d)(struct All_variables *, double**, int);
  void (* exchange_node_f)(struct All_variables *, float**, int);
  void (* temperatures_conform_bcs)(void*);

};

double composition_heating(struct All_variables *, int, int);
void composition_heating_initialize(struct All_variables *);
void composition_heating_report(struct All_variables *);

#ifdef __cplusplus
}
#endif

#endif
