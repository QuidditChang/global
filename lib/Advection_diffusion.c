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
/*   Functions which solve the heat transport equations using Petrov-Galerkin
     streamline-upwind methods. The process is basically as described in Alex
     Brooks PhD thesis (Caltech) which refers back to Hughes, Liu and Brooks.  */

#include <sys/types.h>
#include <math.h>
#include <float.h>
#include <string.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "pices.h"
#include "qvis_limiter.h"
#include "temperature_audit.h"

#include "advection_diffusion.h"
#include "material_properties.h"
#include "parsing.h"
#include "lith_age.h"
#include "phase_change.h"

extern void parallel_process_termination();

static void set_diffusion_timestep(struct All_variables *E);
void thermal_transport_at_gp(struct All_variables *E, int cap,
                                      int element, const double *tgp,
                                      double reference_conductivity,
                                      double *rho_gp,
                                      double *cp_gp, double *kgp,
                                      double *kappa_eff);
static void predictor(struct All_variables *E, double **field,
                      double **fielddot);
static void corrector(struct All_variables *E, double **field,
                      double **fielddot, double **Dfielddot);
static void pg_solver(struct All_variables *E,
                      double **T, double **Tdot, double **DTdot,
                      struct SOURCES Q0,
                      double diff, int bc, unsigned int **FLAGS);
static void pg_shape_fn(struct All_variables *E, int el,
                        struct Shape_function *PG,
                        struct Shape_function_dx *GNx,
                        float VV[4][9], double rtf[4][9],
                        double diffusion, int m);
static void element_residual(struct All_variables *E, int el,
                             struct Shape_function PG,
                             struct Shape_function_dx GNx,
                             struct Shape_function_dA dOmega,
                             float VV[4][9],
                             double **field, double **fielddot,
                             struct SOURCES Q0,
                             double Eres[9], double rtf[4][9],
                             double diff, float **BC,
                             unsigned int **FLAGS, int m);
static void filter(struct All_variables *E);
static void process_heating(struct All_variables *E, int psc_pass);
static void measure_temperature_assimilation(struct All_variables *E);
void print_thermal_budget(struct All_variables *E);
static void apply_smooth_sideTbc(struct All_variables *E);

/* ============================================
   Generic adv-diffusion for temperature field.
   ============================================ */


/***************************************************************/

void advection_diffusion_parameters(struct All_variables *E)
{

    /* Set intial values, defaults & read parameters*/
    int m=E->parallel.me;
    int legacy_found, reference_found;
    float legacy_inputdiffusivity;

    E->pg_cbf_valid = 0;
    memset(E->pg_cbf_residual,0,sizeof(E->pg_cbf_residual));
    pices_parameters(E);
    input_boolean("ADV",&(E->advection.ADVECTION),"on",m);
    input_boolean("filter_temp",&(E->advection.filter_temperature),"off",m);
    input_boolean("monitor_max_T",&(E->advection.monitor_max_T),"on",m);

    input_int("minstep",&(E->advection.min_timesteps),"1",m);
    input_int("maxstep",&(E->advection.max_timesteps),"1000",m);
    input_int("maxtotstep",&(E->advection.max_total_timesteps),"1000000",m);
    input_float("finetunedt",&(E->advection.fine_tune_dt),"0.9",m);
    input_float("fixed_timestep",&(E->advection.fixed_timestep),"0.0",m);
    input_float("adv_gamma",&(E->advection.gamma),"0.5",m);
    input_int("adv_sub_iterations",&(E->advection.temp_iterations),"2,1,nomax",m);

    legacy_found = input_float("inputdiffusivity", &legacy_inputdiffusivity,
                               "-1.0", m);
    reference_found = input_float(
        "reference_conductivity",
        &(E->control.requested_reference_conductivity), "-1.0", m);
    if(!reference_found && legacy_found)
        E->control.requested_reference_conductivity = legacy_inputdiffusivity;
    if((reference_found || legacy_found) &&
       fabs(E->control.requested_reference_conductivity
            - E->control.reference_conductivity)
       > 1.0e-6 * max(1.0, fabs(E->control.reference_conductivity))) {
        fprintf(stderr,
                "reference_conductivity is derived as ks/k0=%e; "
                "remove the deprecated independent value %e\n",
                E->control.reference_conductivity,
                E->control.requested_reference_conductivity);
        parallel_process_termination();
    }

    /* Deschamps (2026) conductivity factors k~ = k~_d * k~_T(T) * k~_C(C):
       kT_exponent = a in k~_T = (300/T_dim)^a  (0 = degenerate, k~_T=1)
       kC_ratio    = R_C in k~_C = 1+(R_C-1)*C_prim  (1 = off, k~_C=1) */
    input_float("kT_exponent",&(E->control.kT_exponent),"0.0",m);
    input_float("kC_ratio",&(E->control.kC_ratio),"1.0",m);
    input_double("ulvz_k_W_mK",&E->control.ulvz_k_W_mK,"0",m);
    input_int("kC_primordial_flavor",
              &(E->control.kC_primordial_flavor),"1,1,nomax",m);
    input_float("kd_mantle_thickness_km",
                &(E->control.kd_mantle_thickness_km),"2890.0",m);
    input_float("kd_transition_depth_km",
                &(E->control.kd_transition_depth_km),"660.0",m);
    input_float("kd_upper_prefactor",
                &(E->control.kd_upper_prefactor),"3.0",m);
    input_float("kd_upper_linear",&(E->control.kd_upper_linear),"15.66",m);
    input_float("kd_upper_quadratic",
                &(E->control.kd_upper_quadratic),"-16.38",m);
    input_float("kd_lower_prefactor",
                &(E->control.kd_lower_prefactor),"5.33",m);
    input_float("kd_lower_linear",&(E->control.kd_lower_linear),"4.98",m);
    input_float("kd_lower_quadratic",
                &(E->control.kd_lower_quadratic),"-0.81",m);

    if(E->control.reference_conductivity < 0.0) {
        fprintf(stderr,
                "reference_conductivity must be non-negative, got %e\n",
                E->control.reference_conductivity);
        parallel_process_termination();
    }
    if(E->control.kC_ratio <= 0.0) {
        fprintf(stderr, "kC_ratio must be positive, got %e\n",
                E->control.kC_ratio);
        parallel_process_termination();
    }
    if(E->control.kd_mantle_thickness_km <= 0.0 ||
       E->control.kd_transition_depth_km < 0.0 ||
       E->control.kd_upper_prefactor <= 0.0 ||
       E->control.kd_lower_prefactor <= 0.0) {
        fprintf(stderr, "invalid kd conductivity-model parameters\n");
        parallel_process_termination();
    }
    return;
}


void advection_diffusion_allocate_memory(struct All_variables *E)
{
  int i,m;

  for(m=1;m<=E->sphere.caps_per_proc;m++)  {
    E->Tdot[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));

    for(i=1;i<=E->lmesh.nno;i++)
      E->Tdot[m][i]=0.0;
    }

  return;
}


void PG_timestep_init(struct All_variables *E)
{
  /* Temperature and composition are initialized after this setup hook.
     std_timestep() computes the field-dependent diffusion limit once those
     fields exist. */
  E->advection.diff_timestep = 1.0e8;

  return;
}


void PG_timestep(struct All_variables *E)
{
    void std_timestep();
    void PG_timestep_solve();

    std_timestep(E);

    PG_timestep_solve(E);

    return;
}



/* =====================================================
   Obtain largest possible timestep (no melt considered)
   =====================================================  */


void std_timestep(struct All_variables *E)
{
    int i,d,n,nel,el,node,m,a;

    float global_fmin();
    void velo_from_element();

    float adv_timestep,t1,t2;
    float ts,uc1,uc2,uc3,uc,size,step,VV[4][9];

    const int dims=E->mesh.nsd;
    const int dofs=E->mesh.dof;
    const int nno=E->lmesh.nno;
    const int lev=E->mesh.levmax;
    const int ends=enodes[dims];
    const int sphere_key = 1;
    FILE *fp;

    nel=E->lmesh.nel;

    if(E->advection.fixed_timestep != 0.0) {
      E->advection.timestep = E->advection.fixed_timestep;
      return;
    }

    set_diffusion_timestep(E);

    adv_timestep = 1.0e8;
    for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(el=1;el<=nel;el++) {

	velo_from_element(E,VV,m,el,sphere_key);
	/* smooth VV if too large */
        for(a=1;a<=ends;a++)   {
                t1 = sqrt(pow(VV[1][a],2)+pow(VV[2][a],2)+pow(VV[3][a],2));
                if(t1>100*E->data.scalev) {
                   t2 = (100*E->data.scalev)/t1;
                   VV[1][a] *= t2;
                   VV[2][a] *= t2;
                   VV[3][a] *= t2;
                }
        }


	uc=uc1=uc2=uc3=0.0;
	for(i=1;i<=ENODES3D;i++) {
	  uc1 += E->N.ppt[GNPINDEX(i,1)]*VV[1][i];
	  uc2 += E->N.ppt[GNPINDEX(i,1)]*VV[2][i];
	  uc3 += E->N.ppt[GNPINDEX(i,1)]*VV[3][i];
        }
	uc = fabs(uc1)/E->eco[m][el].size[1] + fabs(uc2)/E->eco[m][el].size[2] + fabs(uc3)/E->eco[m][el].size[3];

	step = (0.5/uc);
	adv_timestep = min(adv_timestep,step);
      }

    adv_timestep = E->advection.dt_reduced * adv_timestep;

    adv_timestep = 1.0e-32 + min(E->advection.fine_tune_dt*adv_timestep,
				 E->advection.diff_timestep);

    E->advection.timestep = global_fmin(E,adv_timestep);
    if(E->pices.enabled) pices_limit_timestep(E);

     if (E->parallel.me==0)
       fprintf(stderr, "adv_timestep=%g diff_timestep=%g\n",adv_timestep,E->advection.diff_timestep);

    return;
}


/* Use the arrival-age target, as in PICES pre-heat TA, without committing
 * the clock. Called inside each trial after resetting its assimilation ledger.
 * Rejected attempts restore T/Tdot and recompute TA at the reduced dt. */
static void pg_assimilate_before_heat(struct All_variables *E)
{
    double time=E->monitor.elapsed_time;
    void temperatures_conform_bcs();
    void parallel_process_termination();
    if(!E->control.lith_age || !E->control.lith_age_asml ||
       !E->control.lith_age_time || !E->advection.ADVECTION) {
        if(E->parallel.me==0)
            fprintf(stderr,"pg_ta_before_heat requires active PG, lith_age, lith_age_asml and lith_age_time\n");
        parallel_process_termination();
    }
    E->monitor.elapsed_time=time+E->advection.timestep;
    lith_age_conform_tbc(E);
    lith_age_temperature_bound_adj(E,E->mesh.levmax);
    temperatures_conform_bcs(E);
    assimilate_lith_conform_bcs(E);
    temperatures_conform_bcs(E);
    audit_temperature(E,"pg_ta_before_heat",E->advection.last_sub_iterations,-1);
    E->monitor.elapsed_time=time;
}

void PG_timestep_solve(struct All_variables *E)
{

  double Tmaxd();
  void temperatures_conform_bcs();
  void lith_age_conform_tbc();
  void apply_smooth_sideTbc();
  void assimilate_lith_conform_bcs();
  int i,m,psc_pass,iredo, rheo_trick;
  double time0,time1,T_interior1;
  double *DTdot[NCS], *T1[NCS], *Tdot1[NCS];
  FILE *fp;

  if(E->pices.enabled) { pices_advance(E); return; }

  E->pg_cbf_valid = 0;
  audit_temperature(E,"thermal_entry",0,-1);
  E->advection.timesteps++;

  for(m=1;m<=E->sphere.caps_per_proc;m++)
    DTdot[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));


  /* Restart/setup may carry lithosphere TB flags from older runs.
     Clear interior constraints before the first residual evaluation. */
  if(E->control.lith_age && E->control.lith_age_asml)
      temperatures_conform_bcs(E);

  if(E->advection.monitor_max_T) {
     for(m=1;m<=E->sphere.caps_per_proc;m++)  {
         T1[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));
         Tdot1[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));
     }

     for(m=1;m<=E->sphere.caps_per_proc;m++)
         for (i=1;i<=E->lmesh.nno;i++)   {
             T1[m][i] = E->T[m][i];
             Tdot1[m][i] = E->Tdot[m][i];
         }

     /* get the max temperature for old T */
     T_interior1 = Tmaxd(E,E->T);
  }

  E->advection.dt_reduced = 1.0;
  E->advection.last_sub_iterations = 1;


  do {
    E->advection.timestep *= E->advection.dt_reduced;

    iredo = 0;
    /* A rejected thermal attempt must not contribute assimilation heat. */
    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(i=1;i<=E->lmesh.nno;i++)
            E->assim_delta_T[m][i] = 0.0;
    if(E->control.pg_ta_before_heat) pg_assimilate_before_heat(E);
    if (E->advection.ADVECTION) {

      predictor(E,E->T,E->Tdot);
      audit_temperature(E,"predictor",E->advection.last_sub_iterations,-1);

      for(psc_pass=0;psc_pass<E->advection.temp_iterations;psc_pass++)   {
        /* adiabatic, dissipative and latent heating*/
        if(E->control.disptn_number != 0)
          process_heating(E, psc_pass);

	pg_solver(E,E->T,E->Tdot,DTdot,E->convection.heat_sources,
                  E->control.reference_conductivity,1,E->node);
	corrector(E,E->T,E->Tdot,DTdot);
        audit_temperature(E,"corrector",E->advection.last_sub_iterations,psc_pass);
	temperatures_conform_bcs(E);
        audit_temperature(E,"thermal_bcs",E->advection.last_sub_iterations,psc_pass);
	//if(E->sphere.caps==1)  apply_smooth_sideTbc(E);
      }

      if(E->advection.monitor_max_T) {
          /* get the max temperature for new T */
          E->monitor.T_interior = Tmaxd(E,E->T);

          /* if the max temperature changes too much, restore the old
           * temperature field, calling the temperature solver using
           * half of the timestep size */
          if (E->monitor.T_interior/T_interior1 > E->monitor.T_maxvaried) {
              if(E->parallel.me==0) {
                  fprintf(stderr, "max T varied from %e to %e\n",
                          T_interior1, E->monitor.T_interior);
                  fprintf(E->fp, "max T varied from %e to %e\n",
                          T_interior1, E->monitor.T_interior);
              }
              for(m=1;m<=E->sphere.caps_per_proc;m++)
                  for (i=1;i<=E->lmesh.nno;i++)   {
                      E->T[m][i] = T1[m][i];
                      E->Tdot[m][i] = Tdot1[m][i];
                  }
              iredo = 1;
              E->advection.dt_reduced *= 0.5;
              E->advection.last_sub_iterations ++;
          }
      }
    }

  }  while ( iredo==1 && E->advection.last_sub_iterations <= 5);


  /* Never publish a rejected attempt or a step without a thermal solve.
   * Freeze before filter/melt, any post-heat TA, and the next Stokes solve. */
  if(!iredo && E->advection.ADVECTION) CBF_capture_pg_endpoint(E);
  audit_temperature(E,"thermal_accepted",E->advection.last_sub_iterations,-1);

  /* filter temperature to remove over-/under-shoot */
  if(E->advection.filter_temperature)
    filter(E);
  audit_temperature(E,"post_filter",E->advection.last_sub_iterations,-1);

  //Lijun: melt generation test 
  fp=fopen("rheo.dat","r");
  if(fp==NULL) 
	rheo_trick = 0;
  else {
	fscanf(fp,"%d",&(rheo_trick));
	fclose(fp);
  }

  if(rheo_trick==-1) {
    for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(i=1;i<=E->lmesh.nno;i++) 
          if(E->sphere.cap[m].V[3][i] > 500.0) 
              E->T[m][i] += (1.0-E->control.TBCbotval)*E->sphere.cap[m].V[3][i]/500000.0;
	  //else if(E->T[m][i] > E->control.TBCbotval)
	  //    E->T[m][i] -= (1.0-E->control.TBCbotval)*E->sphere.cap[m].V[3][i]/500000.0;
  }
    

  audit_temperature(E,"post_melt",E->advection.last_sub_iterations,-1);
  //end of melt

  E->advection.total_timesteps++;
  E->monitor.elapsed_time += E->advection.timestep;

  if (E->advection.last_sub_iterations==5)
    E->control.keep_going = 0;

  for(m=1;m<=E->sphere.caps_per_proc;m++) {
    free((void *) DTdot[m] );
  }

  if(E->advection.monitor_max_T) {
      for(m=1;m<=E->sphere.caps_per_proc;m++) {
          free((void *) T1[m] );
          free((void *) Tdot1[m] );
      }
  }

  if(E->control.lith_age && !E->control.pg_ta_before_heat) {
      if(E->parallel.me==0) fprintf(stderr,"PG_timestep_solve\n");
      if(E->control.lith_age_asml) lith_age_conform_tbc(E);
      if(E->control.lith_age_time) {
          lith_age_temperature_bound_adj(E,E->mesh.levmax);
          audit_temperature(E,"lith_age_adjust",E->advection.last_sub_iterations,-1);
      }
      if(!E->control.lith_age_asml) lith_age_conform_tbc(E);
      audit_temperature(E,"lith_age_bcs",E->advection.last_sub_iterations,-1);
      if(!E->control.lith_age_asml || !iredo)
          assimilate_lith_conform_bcs(E);
      if(E->control.lith_age_asml) temperatures_conform_bcs(E);
      audit_temperature(E,"post_assimilation",E->advection.last_sub_iterations,-1);
  }

  audit_temperature(E,"thermal_exit",E->advection.last_sub_iterations,-1);
  measure_temperature_assimilation(E);

  if(E->control.disptn_number != 0)
      process_heating(E, 0);
  /* Budget is evaluated by output_time, after the Stokes/tracer update. */


  return;
}


void PG_timestep_solve_back(struct All_variables *E)
{
  if(E->pices.enabled) pices_fail(E,"backward is unsupported");
  E->pg_cbf_valid=0; /* No forward accepted-endpoint cache for reverse steps. */
  if(E->control.pg_ta_before_heat) {
      fprintf(stderr,"pg_ta_before_heat does not support backward integration\n");
      parallel_process_termination();
  }

  double Tmaxd();
  double Tmind();
  double CPU_time0();
  void filter_1();
  void filter_2();
  void predictor();
  void corrector();
  void pg_solver();
  void temperatures_conform_bcs();
  void assimilate_lith_conform_bcs();
  void apply_smooth_sideTbc();
  void surface_z_bc();
  int i,m,psc_pass,iredo,t_iter,i_smth,flag,order;
  double time0,time1,T_interior1,tt1,tt2,ratio;
  double *DTdot[NCS], *T1[NCS], *Tdot1[NCS];
  FILE *fp,*fp1,*fp2;
  float T_max, T_min, v1, v2, timestep_elapsed,diff,t_temp,total_time;
  char input_s[1000],output_1[255],T_plus[255],T_minus[255];

  if(E->control.lith_age && E->control.lith_age_asml) {
      fprintf(stderr,"TA physical relaxation requires the forward PG_timestep_solve path\n");
      parallel_process_termination();
      return;
  }

  E->advection.timesteps++;

  for(m=1;m<=E->sphere.caps_per_proc;m++)  {
    DTdot[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));
    T1[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));
    Tdot1[m]= (double *)malloc((E->lmesh.nno+1)*sizeof(double));
  }

  /*for(m=1;m<=E->sphere.caps_per_proc;m++)
    for (i=1;i<=E->lmesh.nno;i++)   {
        T1[m][i] = E->T[m][i];
        Tdot1[m][i] = E->Tdot[m][i];
    }*/

  //T_interior1 = Tmaxd(E,E->T)-Tmind(E,E->T);
  //T_interior1 = E->control.lith_age_mantle_temp-Tmind(E,E->T);
  
  order = 0;

  E->advection.dt_reduced = 1.0;
  E->advection.last_sub_iterations = 1;

  if(order == 0) 
    fp=fopen("filter_limit","r");
  else
    fp=fopen("filter_limit_adj","r");

  if(!fp) {
      T_max=Tmaxd(E,E->T);
      T_min=Tmind(E,E->T);
      T_max *= 1.1;
      if(T_min<0.0)
        T_min *= 1.1;
      else
        T_min *= 0.9;
      fp=fopen("filter_limit","w");
      fprintf(fp,"%f %f\n",T_max,T_min);
      fclose(fp);
  } 
  else {
      fgets(input_s,1000,fp);
      sscanf(input_s,"%f %f",&T_max,&T_min);
      fclose(fp);
  } 

  T_interior1 = T_max-T_min;

  //if(E->sphere.caps==1)  apply_smooth_sideTbc(E);

  //add another loop to make the actual time equal to fixed timestep
  timestep_elapsed = 0.0;
  t_iter = 0;
  total_time = 0.99*E->advection.fixed_timestep; 
  if(order) total_time = 9.9*E->advection.fixed_timestep;
  //if(order) total_time = 11.0*E->advection.fixed_timestep;
  
  do {
    E->advection.dt_reduced = 1.0;
    E->advection.last_sub_iterations = 0;
    E->advection.timestep = E->advection.fixed_timestep - timestep_elapsed;
    flag = 0;
    
    if(order && timestep_elapsed<0.9*total_time) 
        E->advection.timestep = E->advection.fixed_timestep;
    else if(order)
        E->advection.timestep = 10*E->advection.fixed_timestep - timestep_elapsed;
    
    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for (i=1;i<=E->lmesh.nno;i++)   {
             T1[m][i] = E->T[m][i];
             Tdot1[m][i] = E->Tdot[m][i];
        }
    
    do {
        E->advection.timestep *= E->advection.dt_reduced;
        diff = E->control.reference_conductivity;
        
        iredo = 0;
        if (E->advection.ADVECTION) {
            predictor(E,E->T,E->Tdot);
            
            for(psc_pass=0;psc_pass<E->advection.temp_iterations;psc_pass++)   {
                pg_solver(E,E->T,E->Tdot,DTdot,E->convection.heat_sources,diff,1,E->node);
                corrector(E,E->T,E->Tdot,DTdot);
                temperatures_conform_bcs(E);
 //               if(E->sphere.caps==1)  apply_smooth_sideTbc(E);
            }
        }                /* get the max temperature for new T */
        E->monitor.T_interior = Tmaxd(E,E->T)-Tmind(E,E->T);
        if(E->parallel.me==0){
            fprintf(E->fp,"E->monitor.T_interior=%f,T_interior1=%f,ratio=%f\n",E->monitor.T_interior,T_interior1,E->monitor.T_interior/T_interior1); 
            fflush(E->fp);
        }
        
        if (fabs(E->monitor.T_interior/T_interior1) > E->monitor.T_maxvaried && flag==0) {
              for(m=1;m<=E->sphere.caps_per_proc;m++)
                    for (i=1;i<=E->lmesh.nno;i++)   {
                        E->T[m][i] = T1[m][i];
                        E->Tdot[m][i] = Tdot1[m][i];
                    }
              iredo=1;
              E->advection.dt_reduced = 0.5;
              E->advection.last_sub_iterations ++;
              
              if( E->advection.timestep <= 0.005*E->advection.fixed_timestep || flag == 1) {
                i_smth = 0;
                t_temp = E->advection.timestep;
                E->advection.timestep = 0.2*E->advection.fixed_timestep;
                if(order) E->advection.timestep *= 10;
                if(order) diff = 5*E->control.reference_conductivity;
                do {
                    if(E->parallel.me==0) fprintf(stderr,"Apply smoothing!\n");
                    flag = 1;
                    if(i_smth==0) ratio = 10000;
                    else ratio = E->monitor.T_interior/T_interior1;
                    predictor(E,E->T,E->Tdot);
                    pg_solver(E,E->T,E->Tdot,DTdot,E->convection.heat_sources,diff,1,E->node);
                    corrector(E,E->T,E->Tdot,DTdot);
                    temperatures_conform_bcs(E);
                    E->monitor.T_interior = Tmaxd(E,E->T)-Tmind(E,E->T);
                    if(E->parallel.me==0){
                        fprintf(E->fp,"Smooth_step %d: E->monitor.T_interior_new=%f,ratio=%f\n",i_smth,E->monitor.T_interior,E->monitor.T_interior/T_interior1);
                        fflush(E->fp);
                    }
                    i_smth++;
                } while (E->monitor.T_interior/T_interior1 > 1.01 && E->monitor.T_interior/T_interior1<ratio && i_smth < 50);
                E->advection.timestep = t_temp;
              }

        } //end of if (T_maxvaried)

    }  while ( iredo==1 && E->advection.last_sub_iterations <= 10);

    //if (order == 0) filter_1(E,T_max,T_min);
    if (order == 0) filter(E);

    timestep_elapsed += E->advection.timestep;
    t_iter ++;
    if(E->parallel.me==0){
        fprintf(E->fp,"E->advection.last_sub_iterations=%d, tsolver_iter=%d\n",E->advection.last_sub_iterations,t_iter);
        fprintf(E->fp,"E->advection.timestep=%e, Elapsed timestep=%e\n",E->advection.timestep,timestep_elapsed);
        fflush(E->fp);
    }
  //} while (timestep_elapsed < 0.99*E->advection.fixed_timestep && t_iter < 100);
  } while (timestep_elapsed < total_time && t_iter < 100);

  E->advection.timestep=timestep_elapsed;

  E->advection.total_timesteps++;
  E->monitor.elapsed_time += E->advection.timestep;
        
  if (E->advection.last_sub_iterations==10)
    E->control.keep_going = 0;
              
  for(m=1;m<=E->sphere.caps_per_proc;m++) {
    free((void *) DTdot[m] );
    free((void *) T1[m] );
    free((void *) Tdot1[m] );
  }

  /*if(E->control.lith_age) {
      if(E->parallel.me==0) fprintf(stderr,"PG_timestep_solve\n");
      lith_age_conform_tbc(E);
      assimilate_lith_conform_bcs(E);
  }*/

  return;
} 




/***************************************************************/

static void set_diffusion_timestep(struct All_variables *E)
{
  float min_dx2, ts;
  int m, el, d, i, j, node;
  double local_kappa_max, global_kappa_max;
  double tgp[9], rho_gp[9], cp_gp[9], kgp[9], kappa_eff[9];

  float global_fmin();

  min_dx2 = 1.0e8;
  local_kappa_max = 0.0;
  for(m=1;m<=E->sphere.caps_per_proc;m++)
    for(el=1;el<=E->lmesh.nel;el++)  {
      for(d=1;d<=E->mesh.nsd;d++)    {
	ts = E->eco[m][el].size[d] * E->eco[m][el].size[d];
	min_dx2 = min(min_dx2,ts);
      }

      for(i=1;i<=vpoints[E->mesh.nsd];i++) {
          tgp[i] = 0.0;
          for(j=1;j<=enodes[E->mesh.nsd];j++) {
              node = E->ien[m][el].node[j];
              tgp[i] += E->T[m][node] * E->N.vpt[GNVINDEX(j,i)];
          }
      }
      thermal_transport_at_gp(E, m, el, tgp,
                                E->control.reference_conductivity,
                                rho_gp, cp_gp, kgp, kappa_eff);
      for(i=1;i<=vpoints[E->mesh.nsd];i++)
          local_kappa_max = max(local_kappa_max, kappa_eff[i]);
    }

  min_dx2 = global_fmin(E,min_dx2);
  MPI_Allreduce(&local_kappa_max, &global_kappa_max, 1, MPI_DOUBLE,
                MPI_MAX, E->parallel.world);
  if(global_kappa_max > 0.0)
      E->advection.diff_timestep = 0.5 * min_dx2 / global_kappa_max;
  else
      E->advection.diff_timestep = 1.0e8;

  return;
}


/* ==============================
   predictor and corrector steps.
   ============================== */

static void predictor(struct All_variables *E, double **field,
                      double **fielddot)
{
  int node,m;
  double multiplier;

  multiplier = (1.0-E->advection.gamma) * E->advection.timestep;

  for (m=1;m<=E->sphere.caps_per_proc;m++)
    for(node=1;node<=E->lmesh.nno;node++)  {
      field[m][node] += multiplier * fielddot[m][node] ;
      fielddot[m][node] = 0.0;
    }

  return;
}


static void corrector(struct All_variables *E, double **field,
                      double **fielddot, double **Dfielddot)
{
  int node,m;
  double multiplier;

  multiplier = E->advection.gamma * E->advection.timestep;

  for (m=1;m<=E->sphere.caps_per_proc;m++)
    for(node=1;node<=E->lmesh.nno;node++) {
      field[m][node] += multiplier * Dfielddot[m][node];
      fielddot[m][node] +=  Dfielddot[m][node];
    }

  return;
}


/* ===================================================
   The solution step -- determine residual vector from
   advective-diffusive terms and solve for delta Tdot
   Two versions are available -- one for Cray-style
   vector optimizations etc and one optimized for
   workstations.
   =================================================== */


static void pg_solver(struct All_variables *E,
                      double **T, double **Tdot, double **DTdot,
                      struct SOURCES Q0,
                      double diff, int bc, unsigned int **FLAGS)
{
    void get_global_shape_fn();
    void velo_from_element();

    int el,e,a,i,a1,m;
    double Eres[9],rtf[4][9],t1,t2;  /* correction to the (scalar) Tdot field */
    float VV[4][9];

    struct Shape_function PG;
    struct Shape_function GN;
    struct Shape_function_dA dOmega;
    struct Shape_function_dx GNx;

    const int dims=E->mesh.nsd;
    const int dofs=E->mesh.dof;
    const int ends=enodes[dims];
    const int sphere_key = 1;

    for (m=1;m<=E->sphere.caps_per_proc;m++)
      for(i=1;i<=E->lmesh.nno;i++)
 	 DTdot[m][i] = 0.0;

    for (m=1;m<=E->sphere.caps_per_proc;m++)
       for(el=1;el<=E->lmesh.nel;el++)    {

          velo_from_element(E,VV,m,el,sphere_key);

	  /* smooth VV if too large */
          for(a=1;a<=ends;a++)   {
                t1 = sqrt(pow(VV[1][a],2)+pow(VV[2][a],2)+pow(VV[3][a],2));
                if(t1>100*E->data.scalev) {
                   t2 = (100*E->data.scalev)/t1;
                   VV[1][a] *= t2;
                   VV[2][a] *= t2;
                   VV[3][a] *= t2;
                }
          }

          get_global_shape_fn(E, el, &GN, &GNx, &dOmega, 0,
                              sphere_key, rtf, E->mesh.levmax, m);

          pg_shape_fn(E, el, &PG, &GNx, VV,
                      rtf, diff, m);
          element_residual(E, el, PG, GNx, dOmega, VV, T, Tdot,
                           Q0, Eres, rtf, diff, E->sphere.cap[m].TB,
                           FLAGS, m);

        for(a=1;a<=ends;a++) {
	    a1 = E->ien[m][el].node[a];
	    DTdot[m][a1] += Eres[a];
           }

        } /* next element */

    (E->exchange_node_d)(E,DTdot,E->mesh.levmax);

    for (m=1;m<=E->sphere.caps_per_proc;m++)
      for(i=1;i<=E->lmesh.nno;i++) {
        if(!(E->node[m][i] & (TBX | TBY | TBZ))){
	  DTdot[m][i] *= E->TMass[m][i];         /* lumped mass matrix */
	}	else
	  DTdot[m][i] = 0.0;         /* lumped mass matrix */
      }

    return;
}



/* ===================================================
   Petrov-Galerkin shape functions for a given element
   =================================================== */

static void pg_shape_fn(struct All_variables *E, int el,
                        struct Shape_function *PG,
                        struct Shape_function_dx *GNx,
                        float VV[4][9], double rtf[4][9],
                        double diffusion, int m)
{
    int i,j;
    int *ienm;

    double uc1,uc2,uc3;
    double u1,u2,u3,sint[9];
    double uxse,ueta,ufai,xse,eta,fai,adiff;

    double prod1,unorm,twodiff;

    ienm=E->ien[m][el].node;

    twodiff = 2.0*diffusion;

    uc1 =  uc2 = uc3 = 0.0;

    for(i=1;i<=ENODES3D;i++) {
      uc1 +=  E->N.ppt[GNPINDEX(i,1)]*VV[1][i];
      uc2 +=  E->N.ppt[GNPINDEX(i,1)]*VV[2][i];
      uc3 +=  E->N.ppt[GNPINDEX(i,1)]*VV[3][i];
      }

    uxse = fabs(uc1*E->eco[m][el].size[1]);
    ueta = fabs(uc2*E->eco[m][el].size[2]);
    ufai = fabs(uc3*E->eco[m][el].size[3]);

    xse = (uxse>twodiff)? (1.0-twodiff/uxse):0.0;
    eta = (ueta>twodiff)? (1.0-twodiff/ueta):0.0;
    fai = (ufai>twodiff)? (1.0-twodiff/ufai):0.0;


    unorm = uc1*uc1 + uc2*uc2 + uc3*uc3;

    adiff = (unorm>0.000001)?( (uxse*xse+ueta*eta+ufai*fai)/(2.0*unorm) ):0.0;

    for(i=1;i<=VPOINTS3D;i++)
       sint[i] = rtf[3][i]/sin(rtf[1][i]);

    for(i=1;i<=VPOINTS3D;i++) {
       u1 = u2 = u3 = 0.0;
       for(j=1;j<=ENODES3D;j++)  /* this line heavily used */ {
		u1 += VV[1][j] * E->N.vpt[GNVINDEX(j,i)];
		u2 += VV[2][j] * E->N.vpt[GNVINDEX(j,i)];
	   	u3 += VV[3][j] * E->N.vpt[GNVINDEX(j,i)];
	    }

       for(j=1;j<=ENODES3D;j++) {
            prod1 = (u1 * GNx->vpt[GNVXINDEX(0,j,i)]*rtf[3][i] +
                     u2 * GNx->vpt[GNVXINDEX(1,j,i)]*sint[i] +
                     u3 * GNx->vpt[GNVXINDEX(2,j,i)] ) ;

	    PG->vpt[GNVINDEX(j,i)] = E->N.vpt[GNVINDEX(j,i)] + adiff * prod1;
	    }
       }

   return;
}



void thermal_transport_at_gp(struct All_variables *E, int cap,
                                      int element, const double *tgp,
                                      double reference_conductivity,
                                      double *rho_gp,
                                      double *cp_gp, double *kgp,
                                      double *kappa_eff)
{
    int i, j, node, iz;
    double conductivity_prefactor, kT, sfn;
    const int ends = enodes[E->mesh.nsd];
    const int vpts = vpoints[E->mesh.nsd];

    conductivity_prefactor = conductivity_element_prefactor(
        E, cap, element, reference_conductivity);

    for(i=1;i<=vpts;i++) {
        rho_gp[i] = 0.0;
        cp_gp[i] = 0.0;
        for(j=1;j<=ends;j++) {
            node = E->ien[cap][element].node[j];
            iz = ((node - 1) % E->lmesh.noz) + 1;
            sfn = E->N.vpt[GNVINDEX(j,i)];
            rho_gp[i] += E->refstate.rho[iz] * sfn;
            cp_gp[i] += E->refstate.heat_capacity[iz] * sfn;
        }
        if(rho_gp[i] <= 0.0 || cp_gp[i] <= 0.0 ||
           !isfinite(rho_gp[i]) || !isfinite(cp_gp[i])) {
            fprintf(stderr,
                    "Invalid reference rho/Cp in thermal transport: "
                    "cap=%d element=%d gauss=%d rho_ref=%e Cp=%e\n",
                    cap, element, i, rho_gp[i], cp_gp[i]);
            parallel_process_termination();
        }
        kT = conductivity_temperature_factor(E, tgp[i]);
        kgp[i] = conductivity_prefactor * kT;
        if(E->control.pPv_enabled && E->control.pPv_k_ratio != 1.0) {
            double fraction = pPv_fraction_at_gp(E, cap, element, i, tgp[i]);
            kgp[i] *= pPv_conductivity_factor(E, fraction);
        }
        if(E->control.ulvz_k_W_mK>0.)
            kgp[i] = ulvz_conductivity(kgp[i], E->composition.comp_el[cap][20][element],
                                        E->control.ulvz_k_W_mK/E->data.k0);
        kappa_eff[i] = kgp[i] / (rho_gp[i] * cp_gp[i]);
        if(!isfinite(kgp[i]) || !isfinite(kappa_eff[i]) ||
           kappa_eff[i] < 0.0) {
            fprintf(stderr,
                    "Invalid conductivity/diffusivity: cap=%d element=%d "
                    "gauss=%d kgp=%e kappa_eff=%e\n",
                    cap, element, i, kgp[i], kappa_eff[i]);
            parallel_process_termination();
        }
    }
}


/* ==========================================
   Residual force vector from heat-transport.
   Used to correct the Tdot term.
   =========================================  */

static void element_residual(struct All_variables *E, int el,
                             struct Shape_function PG,
                             struct Shape_function_dx GNx,
                             struct Shape_function_dA dOmega,
                             float VV[4][9],
                             double **field, double **fielddot,
                             struct SOURCES Q0,
                             double Eres[9], double rtf[4][9],
                             double diff, float **BC,
                             unsigned int **FLAGS, int m)
{
    int i,j,a,k,node,nodes[5],d,aid,back_front,onedfns;
    double Q;
    double dT[9];
    double tx1[9],tx2[9],tx3[9],sint[9];
    double v1[9],v2[9],v3[9];
    double kgp[9];   /* Per-Gauss-point normalized conductivity in the diffusion
                        residual. diff is the baseline k/k0 multiplier from
                        reference_conductivity and is also used by pg_shape_fn
                        as the SUPG parameter. */
    double tgp[9];   /* Phase 2: temperature at each Gauss point (for k~_T) */
    double rho_gp[9],cp_gp[9],kappa_eff[9];
    double phase_energy[9];
    double adv_dT,t2[4];
    double T,DT;

    double prod,sfn;
    struct Shape_function1 GM;
    struct Shape_function1_dA dGamma;
    double temp,rho,heating,phase_volume;
    int nz;

    void get_global_1d_shape_fn();

    const int dims=E->mesh.nsd;
    const int dofs=E->mesh.dof;
    const int nno=E->lmesh.nno;
    const int lev=E->mesh.levmax;
    const int ends=enodes[dims];
    const int vpts=vpoints[dims];
    const int diffusion = (diff != 0.0);

    for(i=1;i<=vpts;i++)	{
      dT[i]=0.0;
      tgp[i]=0.0;
      v1[i] = tx1[i]=  0.0;
      v2[i] = tx2[i]=  0.0;
      v3[i] = tx3[i]=  0.0;
      phase_energy[i] = 0.0;
      }

    for(i=1;i<=vpts;i++)
        sint[i] = rtf[3][i]/sin(rtf[1][i]);

    for(j=1;j<=ends;j++)       {
      node = E->ien[m][el].node[j];
      T = field[m][node];
      if(E->node[m][node] & (TBX | TBY | TBZ))
	    DT=0.0;
      else
	    DT = fielddot[m][node];

      for(i=1;i<=vpts;i++)  {
          dT[i] += DT * E->N.vpt[GNVINDEX(j,i)];
          tx1[i] += GNx.vpt[GNVXINDEX(0,j,i)] * T * rtf[3][i];
          tx2[i] += GNx.vpt[GNVXINDEX(1,j,i)] * T * sint[i];
          tx3[i] += GNx.vpt[GNVXINDEX(2,j,i)] * T;
          sfn = E->N.vpt[GNVINDEX(j,i)];
          tgp[i] += T * sfn;   /* Phase 2: interpolate T to Gauss point i */
          v1[i] += VV[1][j] * sfn;
          v2[i] += VV[2][j] * sfn;
          v3[i] += VV[3][j] * sfn;
      }
    }

/*    Q=0.0;
    for(i=0;i<Q0.number;i++)
	  Q += Q0.Q[i] * exp(-Q0.lambda[i] * (E->monitor.elapsed_time+Q0.t_offset));
*/

    /* heat production */
    Q = composition_heating(E,m,el);

    /* should we add a compositional contribution? */
    if(E->control.tracer_enriched){
      /* XXX: change Q and Q0 to be a vector of ncomp elements */

      /* Q = Q0 for C = 0, Q = Q0ER for C = 1, and linearly in
	 between  */
      Q *= (1.0 - E->composition.comp_el[m][0][el]);
      Q += E->composition.comp_el[m][0][el] * E->control.Q0ER;
    }

    nz = ((el-1) % E->lmesh.elz) + 1;
    rho = 0.5 * (E->refstate.rho[nz] + E->refstate.rho[nz+1]);
    thermal_transport_at_gp(E, m, el, tgp, diff, rho_gp, cp_gp,
                              kgp, kappa_eff);

    for(i=1;i<=vpts;i++) {
      double material_dT, rho_g, d_rho_g_dr;
      double q, fraction, dX_dT, dX_dr_pressure;
      int phase_index;

      material_dT = dT[i] + v1[i]*tx1[i] + v2[i]*tx2[i] + v3[i]*tx3[i];
      rho_g = 0.0;
      d_rho_g_dr = 0.0;
      for(j=1;j<=ends;j++) {
        node = E->ien[m][el].node[j];
        nz = ((node-1) % E->lmesh.noz) + 1;
        sfn = E->N.vpt[GNVINDEX(j,i)];
        rho_g += E->refstate.rho[nz] * E->refstate.gravity[nz] * sfn;
        d_rho_g_dr += E->refstate.rho[nz] * E->refstate.gravity[nz]
            * GNx.vpt[GNVXINDEX(2,j,i)];
      }
      for(phase_index=0;phase_index<phase_change_count(E);phase_index++) {
        struct Phase_transition *phase = &E->control.phase[phase_index];
        double entropy = phase_change_entropy(E, phase_index);
        if(entropy == 0.0)
          continue;
        /* form_rtf_bc stores inverse radius in rtf[3]. */
        phase_change_state(phase, E->sphere.ro-1.0/rtf[3][i], tgp[i],
                           1.0, rho_g, d_rho_g_dr,
                           &q, &fraction, &dX_dT, &dX_dr_pressure);
        phase_energy[i] += rho_gp[i]
            * (tgp[i] + E->control.surface_temp) * entropy
            * (dX_dT * material_dT + dX_dr_pressure * v3[i]);
      }
    }

    E->heating_phase[m][el] = 0.0;
    phase_volume = 0.0;
    for(i=1;i<=vpts;i++) {
      double weight=dOmega.vpt[i]*g_point[i].weight[dims-1];
      E->heating_phase[m][el] += phase_energy[i]*weight;
      phase_volume += weight;
    }
    /* Diagnostic only: solver RHS below still uses phase_energy at each GP. */
    E->heating_phase[m][el] /= phase_volume;

    if(E->control.disptn_number == 0)
        heating = rho * Q;
    else
        heating = rho * Q - E->heating_adi[m][el] + E->heating_visc[m][el];

    /* construct residual from this information */

    /* Phase 2: non-dimensional conductivity k~ at each Gauss point, the SINGLE
       injection point for the Deschamps et al. (2026) law
       kgp = diff * k~_d(d) * k~_T(T) * k~_C(C_prim). diff is the cmbhf_v0
       baseline scalar transport coefficient; the k~ terms are relative
       multipliers. k~_d (depth) and k~_C (composition) are per-element;
       k~_T, rho_ref, Cp, and kappa_eff=kgp/(rho_ref*Cp) are evaluated at
       Gauss points.
       T_dim[K] = E->data.Ttop + T_nd*E->data.ref_temperature. Numerical
       undershoot is clamped to Ttop only inside the conductivity factor.

       THREE-LAYER DEGENERACY:
         a=0 (kT_exponent=0) -> kT=1
         R_C=1 (kC_ratio=1)  -> kC=1 */
    if(diffusion){
      for(j=1;j<=ends;j++) {
	Eres[j]=0.0;
	for(i=1;i<=vpts;i++)
	  Eres[j] -=
	    PG.vpt[GNVINDEX(j,i)] * dOmega.vpt[i]
              * ((dT[i] + v1[i]*tx1[i] + v2[i]*tx2[i] + v3[i]*tx3[i])
                 * rho_gp[i] * cp_gp[i] + phase_energy[i]
                 - heating )
              + kgp[i] * dOmega.vpt[i]
              * (GNx.vpt[GNVXINDEX(0,j,i)]*tx1[i]*rtf[3][i] +
                 GNx.vpt[GNVXINDEX(1,j,i)]*tx2[i]*sint[i] +
                 GNx.vpt[GNVXINDEX(2,j,i)]*tx3[i] );
      }
    }

    else { /* no diffusion term */
      for(j=1;j<=ends;j++) {
	Eres[j]=0.0;
	for(i=1;i<=vpts;i++)
          Eres[j] -= PG.vpt[GNVINDEX(j,i)] * dOmega.vpt[i]
              * ((dT[i] + v1[i]*tx1[i] + v2[i]*tx2[i] + v3[i]*tx3[i])
                 * rho_gp[i] * cp_gp[i] + phase_energy[i] - heating);
      }
    }

    /* See brooks etc: the diffusive term is excused upwinding for
       rectangular elements  */

    /* include BC's for fluxes at (nominally horizontal) edges (X-Y plane) */

    if(FLAGS!=NULL) {
      onedfns=0;
      for(a=1;a<=ends;a++)
	if (FLAGS[m][E->ien[m][el].node[a]] & FBZ) {
	  if (!onedfns++) get_global_1d_shape_fn(E,el,&GM,&dGamma,1,m);

	  nodes[1] = loc[loc[a].node_nebrs[0][0]].node_nebrs[2][0];
	  nodes[2] = loc[loc[a].node_nebrs[0][1]].node_nebrs[2][0];
	  nodes[4] = loc[loc[a].node_nebrs[0][0]].node_nebrs[2][1];
	  nodes[3] = loc[loc[a].node_nebrs[0][1]].node_nebrs[2][1];

	  for(aid=0,j=1;j<=onedvpoints[E->mesh.nsd];j++)
	    if (a==nodes[j])
	      aid = j;
	  if(aid==0)
	    printf("%d: mixed up in pg-flux int: looking for %d\n",el,a);

	  if (loc[a].plus[1] != 0)
	    back_front = 0;
	  else back_front = 1;

	  for(j=1;j<=onedvpoints[dims];j++)
	    for(k=1;k<=onedvpoints[dims];k++)
	      Eres[a] += dGamma.vpt[GMVGAMMA(back_front,j)] *
		E->M.vpt[GMVINDEX(aid,j)] * g_1d[j].weight[dims-1] *
		BC[2][E->ien[m][el].node[a]] * E->M.vpt[GMVINDEX(k,j)];
	}
    }

    return;
}


/* Appendix C physical Galerkin RHS. Reuse the production energy kernel;
 * do not substitute the SUPG test function for the paper's N_i. The only
 * diagnostic side effect of element_residual is restored before returning.
 * Sources and T/Tdot must belong to the caller's documented output state.
 * Return the volume-averaged phase term without changing its stored value. */
double CBF_element_thermal_residual(struct All_variables *E, int m, int el,
                                  double rhs[9])
{
    struct Shape_function GN;
    struct Shape_function_dx GNx;
    struct Shape_function_dA dOmega;
    double rtf[4][9], speed, factor;
    double saved_phase = E->heating_phase[m][el], phase;
    float VV[4][9];
    int a;
    void get_global_shape_fn();
    void velo_from_element();

    velo_from_element(E, VV, m, el, 1);
    for(a=1; a<=enodes[E->mesh.nsd]; ++a) {
        speed = sqrt(pow(VV[1][a],2)+pow(VV[2][a],2)+pow(VV[3][a],2));
        if(speed > 100*E->data.scalev) {
            factor = (100*E->data.scalev)/speed;
            VV[1][a] *= factor;
            VV[2][a] *= factor;
            VV[3][a] *= factor;
        }
    }
    get_global_shape_fn(E, el, &GN, &GNx, &dOmega, 0, 1,
                        rtf, E->mesh.levmax, m);
    element_residual(E, el, E->N, GNx, dOmega, VV, E->T, E->Tdot,
                     E->convection.heat_sources, rhs, rtf,
                     E->control.reference_conductivity,
                     E->sphere.cap[m].TB, E->node, m);
    phase=E->heating_phase[m][el];
    E->heating_phase[m][el] = saved_phase;
    return phase;
}


/* This function filters the temperature field. The temperature above   */
/* Tmax0(==1.0) and Tmin0(==0.0) is removed, while conserving the total */
/* energy. See Lenardic and Kaula, JGR, 1993.                           */
static void filter(struct All_variables *E)
{
    double Tsum0,Tmin,Tmax,Tsum1,TDIST,TDIST1;
    int m,i;
    double Tmax1,Tmin1;
    double *rhocp, sum_rhocp, total_sum_rhocp;
    int lev, nz;

    /* min and max temperature for filtering */
    const double Tmin0 = 0.0;
    const double Tmax0 = 1.0;

    Tsum0= Tsum1= 0.0;
    Tmin= Tmax= 0.0;
    Tmin1= Tmax1= 0.0;
    TDIST= TDIST1= 0.0;
    sum_rhocp = 0.0;

    lev=E->mesh.levmax;

    rhocp = (double *)malloc((E->lmesh.noz+1)*sizeof(double));
    for(i=1;i<=E->lmesh.noz;i++)
        rhocp[i] = E->refstate.rho[i] * E->refstate.heat_capacity[i];

    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(i=1;i<=E->lmesh.nno;i++)  {
            nz = ((i-1) % E->lmesh.noz) + 1;

            /* compute sum(rho*cp*T) before filtering, skipping nodes
               that's shared by another processor */
            if(!(E->NODE[lev][m][i] & SKIP))
                Tsum0 += E->T[m][i]*rhocp[nz];

            /* remove overshoot */
            if(E->T[m][i]<Tmin)  Tmin=E->T[m][i];
            if(E->T[m][i]<Tmin0) E->T[m][i]=Tmin0;
            if(E->T[m][i]>Tmax) Tmax=E->T[m][i];
            if(E->T[m][i]>Tmax0) E->T[m][i]=Tmax0;

        }

    /* find global max/min of temperature */
    MPI_Allreduce(&Tmin,&Tmin1,1,MPI_DOUBLE,MPI_MIN,E->parallel.world);
    MPI_Allreduce(&Tmax,&Tmax1,1,MPI_DOUBLE,MPI_MAX,E->parallel.world);

    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(i=1;i<=E->lmesh.nno;i++)  {
            nz = ((i-1) % E->lmesh.noz) + 1;

            /* remvoe undershoot */
            if(E->T[m][i]<=fabs(2*Tmin0-Tmin1))   E->T[m][i]=Tmin0;
            if(E->T[m][i]>=(2*Tmax0-Tmax1))   E->T[m][i]=Tmax0;

            /* sum(rho*cp*T) after filtering */
            if (!(E->NODE[lev][m][i] & SKIP))  {
                Tsum1 += E->T[m][i]*rhocp[nz];
                if(E->T[m][i]!=Tmin0 && E->T[m][i]!=Tmax0) {
                    sum_rhocp += rhocp[nz];
                }

            }

        }

    /* find the difference of sum(rho*cp*T) before/after the filtering */
    TDIST=Tsum0-Tsum1;
    MPI_Allreduce(&TDIST,&TDIST1,1,MPI_DOUBLE,MPI_SUM,E->parallel.world);
    MPI_Allreduce(&sum_rhocp,&total_sum_rhocp,1,MPI_DOUBLE,MPI_SUM,E->parallel.world);
    TDIST=TDIST1/total_sum_rhocp;

    /* keep sum(rho*cp*T) the same before/after the filtering by distributing
       the difference back to nodes */
    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(i=1;i<=E->lmesh.nno;i++)   {
            if(E->T[m][i]!=Tmin0 && E->T[m][i]!=Tmax0)
                E->T[m][i] +=TDIST;
        }

    free(rhocp);
    return;
}


static void process_visc_heating(struct All_variables *E, int m,
                                 double *heating, double *raw, double *capped)
{
    void strain_rate_2_inv();
    int e, ez, i;  // DJB EBA
    double visc, temp, matprop; // DJB EBA
    float *strain_sqr;
    const int vpts = VPOINTS3D;

    strain_sqr = (float*) malloc((E->lmesh.nel+1)*sizeof(float));
    temp = E->control.disptn_number / E->control.Atemp / vpts;

    strain_rate_2_inv(E, m, strain_sqr, 0);

    for(e=1; e<=E->lmesh.nel; e++) {
        ez = (e - 1) % E->lmesh.elz + 1;
        if(E->control.ala_pressure_buoyancy || E->control.eba_formulation)
            matprop = 1.0;
        else
            matprop = 0.5 * (E->refstate.dis[ez] +
                             E->refstate.dis[ez + 1]);
        visc = 0.0;
        for(i = 1; i <= vpts; i++)
            visc += E->EVi[m][(e-1)*vpts + i];

        heating[e] = matprop * temp * visc * strain_sqr[e];  // DJB EBA
        if(raw) raw[e] = heating[e];
        {
            double factor = qvis_cap_factor(E,e,visc/vpts,strain_sqr[e]);
            if(capped) capped[e] = heating[e]*factor;
            if(E->control.qvis_mode == 2) heating[e] *= factor;
        }
    }

    free(strain_sqr);

    return;
}


static void process_adi_heating(struct All_variables *E, int m,
                                double *heating)
{
    int e, ez, i, j;
    double matprop, temp1, temp2;
    const int ends = ENODES3D;

    temp2 = E->control.disptn_number / ends;
    for(e=1; e<=E->lmesh.nel; e++) {
        ez = (e - 1) % E->lmesh.elz + 1;
        if(E->control.ala_pressure_buoyancy || E->control.eba_formulation) {
            matprop = 0.125
                * (E->refstate.thermal_expansivity[ez] +
                   E->refstate.thermal_expansivity[ez + 1])
                * (E->refstate.rho[ez] + E->refstate.rho[ez + 1])
                * (E->refstate.gravity[ez] + E->refstate.gravity[ez + 1]);
        }
        else {
            matprop = 0.0625
                * (E->refstate.thermal_expansivity[ez] +
                   E->refstate.thermal_expansivity[ez + 1])
                * (E->refstate.dis[ez] + E->refstate.dis[ez + 1])
                * (E->refstate.rho[ez] + E->refstate.rho[ez + 1])
                * (E->refstate.gravity[ez] + E->refstate.gravity[ez + 1]);
        }

        temp1 = 0.0;
        for(i=1; i<=ends; i++) {
            j = E->ien[m][e].node[i];
            temp1 += E->sphere.cap[m].V[3][j]
                * (E->T[m][j] + E->control.surface_temp);
        }

        heating[e] = matprop * temp1 * temp2;
    }

    return;
}


static void reset_legacy_phase_heating_fields(struct All_variables *E,
                                              double *heating_latent)
{
    int e;

    for(e=1; e<=E->lmesh.nel; e++)
        heating_latent[e] = 1.0;

    return;
}


static void heating_stats(struct All_variables *E, double **heating,
                          double *total, double *maximum, double *minimum)
{
    int m, e;
    double sum, local_max, local_min;

    sum = 0;
    local_max = -DBL_MAX;
    local_min = DBL_MAX;
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(e=1; e<=E->lmesh.nel; e++) {
            sum += heating[m][e] * E->eco[m][e].area;
            local_max = max(local_max, heating[m][e]);
            local_min = min(local_min, heating[m][e]);
        }
    }

    MPI_Allreduce(&sum, total, 1,
                  MPI_DOUBLE, MPI_SUM, E->parallel.world);
    MPI_Allreduce(&local_max, maximum, 1,
                  MPI_DOUBLE, MPI_MAX, E->parallel.world);
    MPI_Allreduce(&local_min, minimum, 1,
                  MPI_DOUBLE, MPI_MIN, E->parallel.world);

    return;
}


static void process_heating(struct All_variables *E, int psc_pass)
{
    int m;

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        if(psc_pass == 0) {
            /* visc heating does not change between psc_pass, compute only
             * at first psc_pass */
            process_visc_heating(E, m, E->heating_visc[m],
                                 E->heating_visc_raw[m], E->heating_visc_capped[m]);
        }
        process_adi_heating(E, m, E->heating_adi_base[m]);
        memcpy(E->heating_adi[m], E->heating_adi_base[m],
               (E->lmesh.nel+1)*sizeof(double));
        reset_legacy_phase_heating_fields(E, E->heating_latent[m]);
    }

    return;
}


/* Re-evaluate physical sources for the same T/u state used by CBF, including
 * initial output and a Stokes update after thermal advancement. The caller
 * owns temporary output arrays and restores all persistent heating pointers. */
void thermal_heat_sources(struct All_variables *E, int m, double *adi, double *visc, double *raw)
{
    if(E->control.disptn_number != 0) {
        process_adi_heating(E,m,adi);
        process_visc_heating(E,m,visc,raw,NULL);
    }
    else {
        memset(adi,0,(E->lmesh.nel+1)*sizeof(double));
        memset(visc,0,(E->lmesh.nel+1)*sizeof(double));
        if(raw)memset(raw,0,(E->lmesh.nel+1)*sizeof(double));
    }
}

void CBF_heat_sources(struct All_variables *E, int m, double *adi, double *visc)
{
    thermal_heat_sources(E,m,adi,visc,NULL);
}

static void measure_temperature_assimilation(struct All_variables *E)
{
    int m, e, i, a, node, nz;
    double delta_t_gp, rho_gp, cp_gp, integral, volume, weight;
    double rtf[4][9];
    struct Shape_function GN;
    struct Shape_function_dA dOmega;
    struct Shape_function_dx GNx;
    void get_global_shape_fn();

    const int ends = enodes[E->mesh.nsd];
    const int vpts = vpoints[E->mesh.nsd];
    const int lev = E->mesh.levmax;

    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(e=1; e<=E->lmesh.nel; e++)
            E->heating_assim[m][e] = 0.0;

    if(!E->control.lith_age || E->advection.timestep <= 0.0)
        return;

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(e=1; e<=E->lmesh.nel; e++) {
            get_global_shape_fn(E, e, &GN, &GNx, &dOmega, 0, 1,
                                rtf, lev, m);
            integral = 0.0;
            volume = 0.0;
            for(i=1; i<=vpts; i++) {
                delta_t_gp = 0.0;
                rho_gp = cp_gp = 0.0;
                for(a=1; a<=ends; a++) {
                    node = E->ien[m][e].node[a];
                    nz = ((node-1) % E->lmesh.noz) + 1;
                    weight = E->N.vpt[GNVINDEX(a,i)];
                    delta_t_gp += weight * E->assim_delta_T[m][node];
                    rho_gp += weight * E->refstate.rho[nz];
                    cp_gp += weight * E->refstate.heat_capacity[nz];
                }
                weight = dOmega.vpt[i]
                    * g_point[i].weight[E->mesh.nsd-1];
                integral += rho_gp * cp_gp * delta_t_gp * weight
                    / E->advection.timestep;
                volume += weight;
            }
            if(volume > 0.0)
                E->heating_assim[m][e] = integral / volume;
        }
    }

    return;
}


static void print_thermal_row(FILE *fp, const char *name,
                              double total, double maximum, double minimum)
{
    fprintf(fp, "%-20s  %+24.16e  %+24.16e  %+24.16e\n",
            name, total, maximum, minimum);
}


void print_thermal_budget(struct All_variables *E)
{
    int m, e, ez, bad=0, global_bad;
    void parallel_process_termination();
    double Q, rho, rhs[9], boundary[2][4], source_total_W=0.0;
    double total, maximum, minimum;
    const double length=E->data.radius_km*1000.0;
    const double power_scale=(double)E->data.k0*E->data.ref_temperature*length;
    const double density_scale=power_scale/(length*length*length);
    struct CC saved_cc=E->element_Cc;
    struct CCX saved_ccx=E->element_Ccx;
    void CBF_boundary_stats(struct All_variables *, double [2][4]);
    double *qtotal[NCS], *balance[NCS];
    static const char separator[] =
        "==============================================================================\n";
    static const char rule[] =
        "------------------------------------------------------------------------------\n";

    if(E->pices.enabled) return; /* P1 has a separate heat-stage ledger. */

    /* Instantaneous output-state volume sources. Boundary CBF is a separate
     * accepted thermal-endpoint diagnostic; these are not a closure ledger. */
    if(E->control.disptn_number != 0) process_heating(E,0);
    else for(m=1;m<=E->sphere.caps_per_proc;m++) {
        memset(E->heating_visc[m],0,(E->lmesh.nel+1)*sizeof(double));
        memset(E->heating_visc_raw[m],0,(E->lmesh.nel+1)*sizeof(double));
        memset(E->heating_visc_capped[m],0,(E->lmesh.nel+1)*sizeof(double));
        memset(E->heating_adi[m],0,(E->lmesh.nel+1)*sizeof(double));
        memset(E->heating_adi_base[m],0,(E->lmesh.nel+1)*sizeof(double));
    }
    CBF_boundary_stats(E,boundary);
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        qtotal[m] = (double *)malloc((E->lmesh.nel+1)*sizeof(double));
        balance[m] = (double *)malloc((E->lmesh.nel+1)*sizeof(double));
        if(!qtotal[m] || !balance[m]) bad=1;
    }
    MPI_Allreduce(&bad,&global_bad,1,MPI_INT,MPI_MAX,E->parallel.world);
    if(global_bad) parallel_process_termination();
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(e=1; e<=E->lmesh.nel; e++) {
            ez = ((e-1) % E->lmesh.elz) + 1;
            rho = 0.5 * (E->refstate.rho[ez]
                         + E->refstate.rho[ez+1]);
            Q = composition_heating(E,m,e);
            if(E->control.tracer_enriched) {
                Q *= 1.0 - E->composition.comp_el[m][0][e];
                Q += E->composition.comp_el[m][0][e] * E->control.Q0ER;
            }
            E->heating_phase[m][e]=CBF_element_thermal_residual(E,m,e,rhs);
            E->heating_internal[m][e] = rho * Q;
            qtotal[m][e] = E->heating_internal[m][e]
                + E->heating_visc[m][e] - E->heating_adi[m][e]
                - E->heating_phase[m][e]
                + E->heating_assim[m][e];
            balance[m][e] = E->heating_visc[m][e]
                - E->heating_adi_base[m][e];
        }
    }

    if(E->parallel.me == 0) {
        fputs(separator, E->fp);
        fprintf(E->fp, "THERMAL_BUDGET  step=%d time_nd=%.17g state=output_T_solver_Tdot_current_velocity\n",
                E->monitor.solution_cycles,(double)E->monitor.elapsed_time);
        fprintf(E->fp, "BUDGET_SCALES power_W=%.17g density_W_m3=%.17g volume_nd=%.17g schema=2\n",
                power_scale,density_scale,E->mesh.volume);
        fprintf(E->fp, "VOLUME_SOURCES: TOTAL_W; MAX/MIN=W_m-3 (element volume averages)\n");
        fprintf(E->fp, "Qtotal=Qinternal+Qvisc-Qadi-Qphase+Qassim; Qadi/Qphase positive means sink\n");
        fprintf(E->fp, "Qassim=accepted-step imposed lithosphere deltaT/dt; other rows are instantaneous; initial_or_restart=%d\n",
                E->monitor.solution_cycles==E->monitor.solution_cycles_init);
        fputs(rule, E->fp);
        fprintf(E->fp, "%-20s  %24s  %24s  %24s\n",
                "TERM", "TOTAL_W", "MAX_W_m3", "MIN_W_m3");
        fputs(rule, E->fp);
    }

#define PRINT_HEATING_ROW(label, field) do { \
    heating_stats(E, field, &total, &maximum, &minimum); \
    if(E->parallel.me == 0) \
        print_thermal_row(E->fp, label, total*power_scale, maximum*density_scale, minimum*density_scale); \
} while(0)

    PRINT_HEATING_ROW("Qtotal", qtotal);
    source_total_W=total*power_scale;
    PRINT_HEATING_ROW("Qvisc", E->heating_visc);
    PRINT_HEATING_ROW("Qvisc_raw", E->heating_visc_raw);
    PRINT_HEATING_ROW("Qvisc_capped", E->heating_visc_capped);
    PRINT_HEATING_ROW("Qadi", E->heating_adi);
    PRINT_HEATING_ROW("Qadi_base", E->heating_adi_base);
    PRINT_HEATING_ROW("Qphase", E->heating_phase);
    PRINT_HEATING_ROW("Qinternal", E->heating_internal);
    PRINT_HEATING_ROW("Qassim", E->heating_assim);
    PRINT_HEATING_ROW("Qvisc-Qadi_base", balance);
    if(E->control.qvis_mode) {
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(e=1; e<=E->lmesh.nel; e++) {
                balance[m][e] = E->heating_visc_raw[m][e]-E->heating_visc[m][e];
                qtotal[m][e] = E->heating_visc_raw[m][e]-E->heating_visc_capped[m][e];
            }
        PRINT_HEATING_ROW("Qvisc_removed", balance);
        PRINT_HEATING_ROW("Qvisc_potential_removed", qtotal);
    }

#undef PRINT_HEATING_ROW

    if(E->parallel.me == 0) {
        fputs(rule,E->fp);
        fprintf(E->fp,"BOUNDARY_CBF: stage=pg_accepted_thermal_endpoint_pre_filter velocity=thermal_step; TOTAL_W; MAX/MIN=W_m-2; q_surf positive mantle_to_surface; q_botm positive core_to_mantle\n");
        fprintf(E->fp,"%-20s  %24s  %24s  %24s\n","TERM","TOTAL_W","MAX_W_m2","MIN_W_m2");
        print_thermal_row(E->fp,"q_surf",boundary[0][0],boundary[0][1],boundary[0][2]);
        print_thermal_row(E->fp,"q_botm",boundary[1][0],boundary[1][1],boundary[1][2]);
        fprintf(E->fp,"CBF_AREAS surf_m2=%.17g botm_m2=%.17g; nan means unavailable accepted step or non-Dirichlet boundary\n",boundary[0][3],boundary[1][3]);
        fprintf(E->fp,"NET_SOURCE_PLUS_BOUNDARY_W=%.17g (mixed-stage diagnostic only: instantaneous output sources plus thermal-endpoint CBF; not storage or closure)\n",
                source_total_W+boundary[1][0]-boundary[0][0]);
        fputs(separator, E->fp);
        fflush(E->fp);
    }

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        free((void *)qtotal[m]);
        free((void *)balance[m]);
    }
    E->element_Cc=saved_cc; E->element_Ccx=saved_ccx;

    return;
}


static void apply_smooth_sideTbc(E)
    struct All_variables *E;

{
  int i,m;
  float theta,phi,r,g,gap,ramp;
  unsigned int type;

  for(m=1; m<=E->sphere.caps_per_proc;m++)
     for(i=1;i<=E->lmesh.nno;i++) {
        theta = E->sx[m][1][i];
        phi = E->sx[m][2][i];
        r = E->sx[m][3][i];
        g = E->T[m][i] - E->control.TBCbotval;
        gap = 0.1;
        ramp = 0.05;

        if(theta > E->control.theta_max-gap)
             if(theta > E->control.theta_max-ramp)
               g = 0.0;
             else {
               g = g+(0.0-g)*(theta-(E->control.theta_max-gap))/(gap-ramp);
             }
        if(theta < E->control.theta_min+gap)
             if(theta < E->control.theta_min+ramp)
               g = 0.0;
             else {
               g = g+(0.0-g)*((E->control.theta_min+gap)-theta)/(gap-ramp);
             }
        if(phi > E->control.fi_max-gap)
             if(phi > E->control.fi_max-ramp)
               g = 0.0;
             else {
               g = g+(0.0-g)*(phi-(E->control.fi_max-gap))/(gap-ramp);
             }
        if(phi < E->control.fi_min+gap)
             if(phi < E->control.fi_min+ramp)
               g = 0.0;
             else {
               g = g+(0.0-g)*((E->control.fi_min+gap)-phi)/(gap-ramp);
             }

        E->T[m][i] = g + E->control.TBCbotval;


     }

  return;
}
