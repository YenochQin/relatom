APP_NAME = ci-solver_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rci_common mpi_module spin_angular breit_angular_support davidson_eigensolver core relatom_base
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	ci_restart_rows.o \
	multiply_sparse_hamiltonian.o \
	tabulate_breit_integrals_1_mpi.o \
	tabulate_breit_integrals_2_mpi.o \
	tabulate_slater_integrals_mpi.o \
	read_ci_options.o \
	initialize_dense_eigenvectors.o \
	initialize_sparse_eigenvectors.o \
	read_ci_mixing_coefficients_mpi.o \
	read_ci_restart.o \
	multiply_restart_hamiltonian.o \
	ci_block_solution.o \
	diagonalize_hamiltonian_block.o \
	tabulate_self_energy_integrals.o \
	open_mixing_output_mpi.o \
	connect_ci_restart_file.o \
	open_summary_file.o \
	write_input_summary.o \
	assemble_hamiltonian_block.o \
	ci_assembly.o \
	assemble_ci_matrix.o \
	assemble_ci_matrix_from_restart.o \
	solve_hamiltonian_blocks.o \
	rci_mpi_main.o

include ../common/legacy-rci.mk
