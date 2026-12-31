APP_NAME = biorthtransform_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = biorthogonal_common spin_angular breit_angular_support mpi_module core relatom_base
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	biorthogonal_budget_mpi.o \
	open_biorthogonal_angular_cache.o \
	select_biorthogonal_symmetries.o \
	read_state_mixing_coefficients.o \
	prepare_biorthogonal_subshells.o \
	read_biorthogonal_mcp.o \
	transfer_driver.o \
	write_biorthogonal_mcp.o \
	configure_radial_grid.o \
	transform_ci_coefficients.o \
	biorthogonal_rotation.o \
	biorthtransform_mpi_main.o

include ../common/legacy-biorthogonal.mk
