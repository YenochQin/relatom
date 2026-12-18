APP_NAME = spin-angular_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rangular_support spin_angular breit_angular_support mpi_module core grasp_shared
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	angular_sort_budget_mpi.o \
	angular_parent_input.o \
	rangular_mpi_input.o \
	read_calculation_options.o \
	write_mcp_sparsity_summary_mpi.o \
	configure_debug_output.o \
	configure_debug_output_mpi.o \
	open_mcp_outputs_mpi.o \
	compute_mcp_angular_coefficients_mpi.o \
	rangular_mpi_main.o

include ../../lib/spin-angular_support/legacy-rangular.mk
