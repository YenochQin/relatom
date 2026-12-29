APP_NAME = transition_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = transition_common davidson_eigensolver spin_angular breit_angular_support mpi_module core relatom_base
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	calculate_biorthogonal_overlap.o \
	read_multipole_options.o \
	read_transition_options.o \
	load_initial_transition_basis.o \
	load_final_transition_basis.o \
	merge_transition_basis_records.o \
	merge_transition_csf_bases.o \
	transition_mpi_coordination.o \
	rtransition_mpi_main.o

include ../common/legacy-transition.mk
