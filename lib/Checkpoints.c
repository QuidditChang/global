/*
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

#include <sys/file.h>
#include <unistd.h>
#include <math.h>
#include <string.h>
#include "global_defs.h"
#include "pices.h"
#include "temperature_audit.h"
#include "composition_related.h"

/* Private function prototypes */
static void backup_file(const char *output_file);
static void write_sentinel(FILE *fp);
static void read_sentinel(FILE *fp, int me);

static void general_checkpoint(struct All_variables *E, FILE *fp);
static void tracer_checkpoint(struct All_variables *E, FILE *fp);
static void composition_checkpoint(struct All_variables *E, FILE *fp);
static void energy_checkpoint(struct All_variables *E, FILE *fp);
static void momentum_checkpoint(struct All_variables *E, FILE *fp);

static void read_general_checkpoint(struct All_variables *E, FILE *fp);
static void read_tracer_checkpoint(struct All_variables *E, FILE *fp);
static void read_composition_checkpoint(struct All_variables *E, FILE *fp);
static void read_energy_checkpoint(struct All_variables *E, FILE *fp);
static void read_momentum_checkpoint(struct All_variables *E, FILE *fp);


/* Restore the clock before mesh initialization reads age-dependent forcing.
 * Keep solution_cycles at its initialization value: boundary-reader allocation
 * is guarded by solution_cycles==0. The full checkpoint restores it later. */
void read_checkpoint_initial_time(struct All_variables *E)
{
    char path[255];
    FILE *fp;
    int h[8],bad=0,allbad;
    float t[3]={0,0,0},lo[3],hi[3];
    void parallel_process_termination();
    snprintf(path,sizeof(path),"%s.chkpt.%d.%d",E->control.old_P_file,
             E->parallel.me,E->monitor.solution_cycles_init);
    if(E->pices.enabled) pices_checkpoint_preflight(E,path);
    fp=fopen(path,"rb");
    if(!fp)bad=1;
    else {
        if(fread(h,sizeof(int),8,fp)!=8 || fread(t,sizeof(float),3,fp)!=3)bad=1;
        if(fclose(fp)!=0)bad=1;
        if(!bad && (h[0]!=E->lmesh.nox || h[1]!=E->lmesh.noy || h[2]!=E->lmesh.noz ||
            h[3]!=E->parallel.nprocx || h[4]!=E->parallel.nprocy ||
            h[5]!=E->parallel.nprocz || h[6]!=E->sphere.caps_per_proc ||
            h[7]!=E->monitor.solution_cycles_init || !isfinite(t[0]) || t[0]<0 ||
            !isfinite(t[1]) || t[1]<0 || !isfinite(t[2])))bad=1;
    }
    if(bad)fprintf(stderr,"Invalid or missing restart clock header: %s\n",path);
    MPI_Allreduce(&bad,&allbad,1,MPI_INT,MPI_MAX,E->parallel.world);
    if(allbad)parallel_process_termination();
    MPI_Allreduce(t,lo,3,MPI_FLOAT,MPI_MIN,E->parallel.world);
    MPI_Allreduce(t,hi,3,MPI_FLOAT,MPI_MAX,E->parallel.world);
    bad=(lo[0]!=hi[0] || lo[1]!=hi[1] || lo[2]!=hi[2]);
    if(bad) {
        if(E->parallel.me==0)fprintf(stderr,"Restart timing differs between ranks\n");
        parallel_process_termination();
    }
    E->monitor.elapsed_time=t[0];
    E->control.start_age=t[2];
    if(E->parallel.me==0) {
        fprintf(E->fp,"RESTART_CLOCK_PRELOAD step=%d time_nd=%.17g start_age_Ma=%.17g\n",
                h[7],(double)t[0],(double)t[2]);
        fflush(E->fp);
    }
}


void output_checkpoint(struct All_variables *E)
{
    char output_file[255], final_file[255];
    FILE *fp1;

    if(E->pices.enabled && !E->pices.checkpoint) return;

    sprintf(output_file, "%s.chkpt.%d.%d", E->control.data_file,
            E->parallel.me, E->monitor.solution_cycles);

    if(E->pices.enabled) {
        strcpy(final_file,output_file);
        if(snprintf(output_file,sizeof(output_file),"%s.tmp",final_file)>=(int)sizeof(output_file)) pices_fail(E,"checkpoint path too long");
    }

    /* Disable the backup since the filename is unique. */
    /* backup_file(output_file); */

    fp1 = fopen(output_file, "wb");
    if(E->pices.enabled && !fp1) pices_fail(E,"checkpoint open failed");

    /* checkpoint for general information */
    /* this must be the first to be checkpointed */
    general_checkpoint(E, fp1);

    /* checkpoint for energy equation */
    energy_checkpoint(E, fp1);

    /* checkpoint for momentum equation */
    momentum_checkpoint(E, fp1);

    /* checkpoint for tracer/composition */
    if(E->control.tracer) {
        tracer_checkpoint(E, fp1);

        if(E->composition.on)
            composition_checkpoint(E, fp1);
    }

    if(E->pices.enabled) {
        if(ferror(fp1) || fflush(fp1) || fsync(fileno(fp1))) pices_fail(E,"checkpoint write failed");
        if(fclose(fp1)) pices_fail(E,"checkpoint close failed");
        pices_checkpoint_publish(E,output_file,final_file);
    } else fclose(fp1);
    return;
}


void read_checkpoint(struct All_variables *E)
{
    void initialize_material(struct All_variables *E);
    void initial_viscosity(struct All_variables *E);
    float find_age_in_MY(struct All_variables *E);

    char output_file[255];
    FILE *fp;

    /* open the checkpoint file */
    snprintf(output_file, 254, "%s.chkpt.%d.%d", E->control.old_P_file,
             E->parallel.me, E->monitor.solution_cycles_init);
    if(E->pices.enabled) pices_checkpoint_preflight(E,output_file);
    fp = fopen(output_file, "rb");
    if(fp == NULL) {
        fprintf(stderr, "Cannot open file: %s\n", output_file);
        exit(-1);
    }

    /* check mesh information in the checkpoint file */
    read_general_checkpoint(E, fp);

    /* init E->mat */
    initialize_material(E);

    /* read energy information in the checkpoint file */
    read_energy_checkpoint(E, fp);
    audit_temperature(E,"checkpoint_loaded",0,-1);

    /* read momentum information in the checkpoint file */
    read_momentum_checkpoint(E, fp);

    /* read tracer/composition information in the checkpoint file */
    if(E->control.tracer) {
        /* Loading the same checkpoint is not a new geological-age crossing. */
        E->trench_visit_age=(int)find_age_in_MY(E);
        read_tracer_checkpoint(E, fp);

        if(E->composition.on)
            read_composition_checkpoint(E, fp);
    }

    fclose(fp);

    if(E->pices.enabled) {
        pices_checkpoint_restore_state(E,output_file);
        pices_restore(E);
        pices_checkpoint_check_state(E,output_file);
    }

    /* finally, init viscosity */
    /* Schema 4 restores the accepted viscosity used by the next heat step. */
    if(!E->pices.enabled || !pices_checkpoint_coupled(E)) initial_viscosity(E);

    return;
}


static void backup_file(const char *output_file)
{
    char bak_file[255];
    int ierr;

    /* check the existence of output_file */
    if(access(output_file, F_OK) == 0) {
        /* if exist, renamed it to back up */
        sprintf(bak_file, "%s.bak", output_file);
        ierr = rename(output_file, bak_file);
        if(ierr != 0) {
            fprintf(stderr, "Warning, cannot backup checkpoint files\n");
        }
    }

    return;
}


static void write_sentinel(FILE *fp)
{
    int a[4] = {0, 0, 0, 0};

    fwrite(a, sizeof(int), 4, fp);
}


static void read_sentinel(FILE *fp, int me)
{
    int i, a[4];
    int nonzero = 0;

    fread(a, sizeof(int), 4, fp);

    /* check whether a[i] are all zero */
    for(i=0; i<4; i++)
        nonzero |= a[i];

    if(nonzero) {
        fprintf(stderr, "Error in reading checkpoint file: wrong sentinel, "
                "me=%d\n", me);
        exit(-1);
    }

    return;
}


static void general_checkpoint(struct All_variables *E, FILE *fp)
{
    /* write mesh information */
    fwrite(&(E->lmesh.nox), sizeof(int), 1, fp);
    fwrite(&(E->lmesh.noy), sizeof(int), 1, fp);
    fwrite(&(E->lmesh.noz), sizeof(int), 1, fp);
    fwrite(&(E->parallel.nprocx), sizeof(int), 1, fp);
    fwrite(&(E->parallel.nprocy), sizeof(int), 1, fp);
    fwrite(&(E->parallel.nprocz), sizeof(int), 1, fp);
    fwrite(&(E->sphere.caps_per_proc), sizeof(int), 1, fp);

    /* write timing information */
    fwrite(&(E->monitor.solution_cycles), sizeof(int), 1, fp);
    fwrite(&(E->monitor.elapsed_time), sizeof(float), 1, fp);
    fwrite(&(E->advection.timestep), sizeof(float), 1, fp);
    fwrite(&(E->control.start_age), sizeof(float), 1, fp);

    return;
}


static void read_general_checkpoint(struct All_variables *E, FILE *fp)
{
    int tmp[7];
    double dtmp;

    /* read mesh information */
    fread(tmp, sizeof(int), 7, fp);

    if((tmp[0] != E->lmesh.nox) ||
       (tmp[1] != E->lmesh.noy) ||
       (tmp[2] != E->lmesh.noz) ||
       (tmp[3] != E->parallel.nprocx) ||
       (tmp[4] != E->parallel.nprocy) ||
       (tmp[5] != E->parallel.nprocz) ||
       (tmp[6] != E->sphere.caps_per_proc)) {

        fprintf(stderr, "Error in reading checkpoint file: mesh, me=%d\n",
                E->parallel.me);
        fprintf(stderr, "%d %d %d %d %d %d %d\n",
                tmp[0], tmp[1], tmp[2], tmp[3],
                tmp[4], tmp[5], tmp[6]);
        exit(-1);
    }

    /* read timing information */
    fread(&(E->monitor.solution_cycles), sizeof(int), 1, fp);
    fread(&(E->monitor.elapsed_time), sizeof(float), 1, fp);
    fread(&(E->advection.timestep), sizeof(float), 1, fp);
    fread(&(E->control.start_age), sizeof(float), 1, fp);

    E->advection.timesteps = E->monitor.solution_cycles;

    return;
}


/* Only for one-based arrays. Keep the existing on-disk slot at index
 * zero, but never put allocator residue in a PICES checkpoint or digest.
 * Do not modify live fields or the zero-based velocity equation vector. */
static void write_one_based(struct All_variables *E, FILE *fp,
                            const void *values, size_t width, size_t n)
{
    static const unsigned char zero[sizeof(double)+sizeof(int)]={0};
    if(!E->pices.enabled) {
        fwrite(values,width,n+1,fp);
        return;
    }
    if(width>sizeof(zero) || fwrite(zero,width,1,fp)!=1 ||
       fwrite((const unsigned char *)values+width,width,n,fp)!=n)
        pices_fail(E,"checkpoint array write failed");
}

static void tracer_checkpoint(struct All_variables *E, FILE *fp)
{
    int m, i;

    write_sentinel(fp);

    fwrite(&(E->trace.number_of_basic_quantities), sizeof(int), 1, fp);
    fwrite(&(E->trace.number_of_extra_quantities), sizeof(int), 1, fp);
    fwrite(&(E->trace.nflavors), sizeof(int), 1, fp);
    fwrite(&(E->trace.ilast_tracer_count), sizeof(int), 1, fp);

    for(m=1; m<=E->sphere.caps_per_proc; m++)
        fwrite(&(E->trace.ntracers[m]), sizeof(int), 1, fp);

    /* the 0-th element of basicq/extraq/ielement is not init'd
     * and won't be used when read it. */
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(i=0; i<6; i++) {
            write_one_based(E,fp,E->trace.basicq[m][i],sizeof(double),E->trace.ntracers[m]);
        }
        for(i=0; i<E->trace.number_of_extra_quantities; i++) {
            write_one_based(E,fp,E->trace.extraq[m][i],sizeof(double),E->trace.ntracers[m]);
        }
        write_one_based(E,fp,E->trace.ielement[m],sizeof(int),E->trace.ntracers[m]);
    }

    return;
}


static void read_tracer_checkpoint(struct All_variables *E, FILE *fp)
{
    void count_tracers_of_flavors(struct All_variables *E);
    void allocate_tracer_arrays();

    int m, i, itmp;

    read_sentinel(fp, E->parallel.me);

    fread(&itmp, sizeof(int), 1, fp);
    if (itmp != E->trace.number_of_basic_quantities) {
        fprintf(stderr, "Error in reading checkpoint file: tracer basicq, me=%d\n",
                E->parallel.me);
        fprintf(stderr, "%d\n", itmp);
        exit(-1);

    }

    fread(&itmp, sizeof(int), 1, fp);
    if (itmp != E->trace.number_of_extra_quantities) {
        fprintf(stderr, "Error in reading checkpoint file: tracer extraq, me=%d\n",
                E->parallel.me);
        fprintf(stderr, "%d\n", itmp);
        exit(-1);

    }

    fread(&itmp, sizeof(int), 1, fp);
    if (itmp != E->trace.nflavors) {
        fprintf(stderr, "Error in reading checkpoint file: tracer nflavors, me=%d\n",
                E->parallel.me);
        fprintf(stderr, "%d\n", itmp);
        exit(-1);

    }

    fread(&itmp, sizeof(int), 1, fp);
    E->trace.ilast_tracer_count = itmp;

    /* # of tracers, allocate memory */
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        fread(&itmp, sizeof(int), 1, fp);
        allocate_tracer_arrays(E, m, itmp);
        E->trace.ntracers[m] = itmp;
    }

    /* read tracer data */
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(i=0; i<6; i++) {
            fread(E->trace.basicq[m][i], sizeof(double),
                  E->trace.ntracers[m]+1, fp);
        }
        for(i=0; i<E->trace.number_of_extra_quantities; i++) {
            fread(E->trace.extraq[m][i], sizeof(double),
                  E->trace.ntracers[m]+1, fp);
        }
        fread(E->trace.ielement[m], sizeof(int),
              E->trace.ntracers[m]+1, fp);
    }

    /* init E->trace.ntracer_flavor */
    if(E->pices.enabled) {
        if(E->trace.nflavors>0) recount_tracers_of_flavors(E);
    } else count_tracers_of_flavors(E);

    return;
}


static void composition_checkpoint(struct All_variables *E, FILE *fp)
{
    int i, m;

    write_sentinel(fp);

    fwrite(&(E->composition.ncomp), sizeof(int), 1, fp);
    fwrite(E->composition.bulk_composition, sizeof(double),
           E->composition.ncomp, fp);
    fwrite(E->composition.initial_bulk_composition, sizeof(double),
           E->composition.ncomp, fp);

    /* the 0-th element of comp_el is not init'd
     * and won't be used when read it. */
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(i=0; i<E->composition.ncomp; i++)
            write_one_based(E,fp,E->composition.comp_el[m][i],sizeof(double),E->lmesh.nel);
    }

    return;
}


static void read_composition_checkpoint(struct All_variables *E, FILE *fp)
{
    double tmp;
    int m, i, itmp;

    read_sentinel(fp, E->parallel.me);

    fread(&itmp, sizeof(int), 1, fp);
    if (itmp != E->composition.ncomp) {
        fprintf(stderr, "Error in reading checkpoint file: ncomp, me=%d\n",
                E->parallel.me);
        fprintf(stderr, "%d\n", itmp);
        exit(-1);
    }

    fread(E->composition.bulk_composition, sizeof(double),
          E->composition.ncomp, fp);

    fread(E->composition.initial_bulk_composition, sizeof(double),
          E->composition.ncomp, fp);

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        for(i=0; i<E->composition.ncomp; i++)
            fread(E->composition.comp_el[m][i], sizeof(double),
                  E->lmesh.nel+1, fp);
    }

    /* init E->composition.comp_node */
    map_composition_to_nodes(E);

    /* preventing uninitialized access */
    E->trace.istat_iempty = 0;

    for (i=0; i<E->composition.ncomp; i++) {
        E->composition.error_fraction[i] = E->composition.bulk_composition[i]
        / E->composition.initial_bulk_composition[i] - 1.0;
    }

    return;
}


static void energy_checkpoint(struct All_variables *E, FILE *fp)
{
    int m;

    write_sentinel(fp);

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        write_one_based(E,fp,E->T[m],sizeof(double),E->lmesh.nno);
        write_one_based(E,fp,E->Tdot[m],sizeof(double),E->lmesh.nno);
    }

    return;
}


static void read_energy_checkpoint(struct All_variables *E, FILE *fp)
{
    int m;

    read_sentinel(fp, E->parallel.me);

    /* the 0-th element of T/Tdot is not init'd
     * and won't be used when read it. */
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        fread(E->T[m], sizeof(double), E->lmesh.nno+1, fp);
        fread(E->Tdot[m], sizeof(double), E->lmesh.nno+1, fp);
    }

    return;
}


static void momentum_checkpoint(struct All_variables *E, FILE *fp)
{
    int m, i;
    int lev = E->mesh.levmax;

    write_sentinel(fp);

    fwrite(&(E->monitor.vdotv), sizeof(float), 1, fp);
    fwrite(&(E->monitor.incompressibility), sizeof(float), 1, fp);

    /* the 0-th element of P/NP/EVI/VI is not init'd
     * and won't be used when read it. */
    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        /* Pressure at equation points */
        write_one_based(E,fp,E->P[m],sizeof(double),E->lmesh.npno);

        /* velocity at equation points */
        fwrite(E->U[m], sizeof(double), E->lmesh.neq, fp);
    }

    return;
}


static void read_momentum_checkpoint(struct All_variables *E, FILE *fp)
{
    void v_from_vector();
    void p_to_nodes();

    int m, i;
    int lev = E->mesh.levmax;

    read_sentinel(fp, E->parallel.me);

    fread(&(E->monitor.vdotv), sizeof(float), 1, fp);
    fread(&(E->monitor.incompressibility), sizeof(float), 1, fp);

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        /* Pressure at equation points */
        fread(E->P[m], sizeof(double), E->lmesh.npno+1, fp);

        /* velocity at equation points */
        fread(E->U[m], sizeof(double), E->lmesh.neq, fp);
    }

    /* update velocity array */
    v_from_vector(E);

    /* init E->NP */
    p_to_nodes(E, E->P, E->NP, lev);

    return;
}


