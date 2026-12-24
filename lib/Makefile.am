## Process this file with automake to produce Makefile.in
##
##<LicenseText>
##
## CitcomS by Louis Moresi, Shijie Zhong, Lijie Han, Eh Tan,
## Clint Conrad, Michael Gurnis, and Eun-seo Choi.
## Copyright (C) 1994-2005, California Institute of Technology.
##
## This program is free software; you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation; either version 2 of the License, or
## (at your option) any later version.
##
## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program; if not, write to the Free Software
## Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
##
##</LicenseText>

# $Id: Makefile.am 7864 2007-08-22 01:00:12Z becker $

noinst_LIBRARIES =
lib_LTLIBRARIES =

if COND_PYRE

if COND_EMBEDDING
    # static library
    noinst_LIBRARIES += libCitcomS.a
else
    # shared library (libtool)
    lib_LTLIBRARIES += libCitcomS.la
endif

else
    # static library
    noinst_LIBRARIES += libCitcomS.a
endif

AM_CPPFLAGS =
if COND_HDF5
    AM_CPPFLAGS += -DUSE_HDF5
endif

# static library
libCitcomS_a_CFLAGS = $(AM_CFLAGS) # hack for automake
libCitcomS_a_SOURCES = $(sources)

# shared library (libtool)
libCitcomS_la_LDFLAGS = -release $(VERSION)
libCitcomS_la_SOURCES = $(sources)

sources = Pices_motion.c Pices_benchmark.c pices_benchmark.h Pices.c pices_gp4.h momentum.h heat_gp4.h direct_heat.h direct_stage.h m1_timing.h w85_tracer.h w85_sampling.h w85_phase.h w85_stokes.h w85_reservoir.h Pices_composition_volume.c pices_composition_volume.h Pices_volume_audit.c pices_volume_audit.h Pices_volume_control.c pices_volume_control.h pices_volume_control_math.h pices_coverage_stats.h Pices_projection.c Pices_checkpoint.c pices.h pices_sha256.h \
	Advection_diffusion.c \
	advection_diffusion.h \
	temperature_audit.h \
	qvis_limiter.h \
	CBF_face_geometry.h \
	CBF_native_output.h \
	CBF_binary.h \
	CBF_fast.h \
	advection.h \
	BC_util.c \
	Checkpoints.c \
	checkpoints.h \
	Citcom_init.c \
	citcom_init.h \
	Composition_related.c \
	composition_related.h \
	Construct_arrays.c \
	Convection.c \
	convection_variables.h \
	Determine_net_rotation.c \
	Drive_solvers.c \
	drive_solvers.h \
	Element_calculations.c \
	element_definitions.h \
	General_matrix_functions.c \
	global_defs.h \
	Steinberger_nuref.h \
	Ggrd_handling.c \
	Global_operations.c \
	hdf5_related.h \
	Initial_temperature.c \
	initial_temperature.h \
	Instructions.c \
	Interuption.c \
	interuption.h \
	lith_age.h \
	lith_age_weight.h \
	Lith_age.c \
	Material_properties.c \
	material_properties.h \
	Nodal_mesh.c \
	Npz_writer.c \
	npz_writer.h \
	Output.c \
	output.h \
	Profile_output.c \
	Output_gzdir.c \
	Output_h5.c \
	output_h5.h \
	Pan_problem_misc_functions.c \
	parallel_related.h \
	Parallel_util.c \
	Parsing.c \
	parsing.h \
	Phase_change.c \
	phase_change.h \
	Problem_related.c \
	Process_buoyancy.c \
	Shape_functions.c \
	Size_does_matter.c \
	Solver_conj_grad.c \
	Solver_multigrid.c \
	solver.h \
	sphere_communication.h \
	Sphere_harmonics.c \
	Sphere_util.c \
	Stokes_flow_Incomp.c \
	Topo_gravity.c \
	tracer_defs.h \
	Tracer_setup.c Tracer_seed.c tracer_seed.h tracer_seed_math.h \
	viscosity_descriptions.h \
	Viscosity_structures.c \
	Full_boundary_conditions.c \
	Full_geometry_cartesian.c \
	Full_lith_age_read_files.c \
	Full_parallel_related.c \
	Full_read_input_from_files.c \
	Full_solver.c \
	Full_sphere_related.c \
	Full_tracer_advection.c \
	Full_version_dependent.c \
	Regional_boundary_conditions.c \
	Regional_geometry_cartesian.c \
	Regional_lith_age_read_files.c \
	Regional_parallel_related.c \
	Regional_read_input_from_files.c \
	Regional_solver.c \
	Regional_sphere_related.c \
	Regional_tracer_advection.c \
	Regional_version_dependent.c

EXTRA_DIST = \
	Obsolete.c \
	Full_obsolete.c \
	Regional_obsolete.c

## end of Makefile.am
