APP_NAME = spin-angular_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rangular_support angular_mpi_runtime angular_runtime relatom_base
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	angular_block_request.o \
	angular_sort_budget_mpi.o \
	angular_parent_input.o \
	rangular_mpi_input.o \
	read_calculation_options.o \
	write_mcp_sparsity_summary_mpi.o \
	open_mcp_outputs_mpi.o \
	angular_mpi_block.o \
	compute_mcp_angular_coefficients_mpi.o \
	angular_mpi_run.o \
	rangular_mpi_main.o

include ../common/legacy-rangular.mk
