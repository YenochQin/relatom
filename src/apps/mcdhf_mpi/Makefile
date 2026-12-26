APP_NAME = mcdhf_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rmcdhf_common wavefunction_quality mpi_module davidson_eigensolver core grasp_shared
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	rmcdhf_mcp_io.o \
	mcp_density_contractions.o \
	assemble_orbital_potential_coefficients.o \
	build_exchange_radial_potential.o \
	build_direct_radial_potential.o \
	build_orbital_potential_mpi.o \
	check_orbital_damping.o \
	read_eol_level_weights.o \
	read_eol_average_options_mpi.o \
	read_scf_options_mpi.o \
	calculate_lagrange_multipliers_mpi.o \
	scf_phase_probe_mpi.o \
	improve_orbital_mpi.o \
	update_scf_mixing_mpi.o \
	load_csf_basis_data_mpi.o \
	configure_debug_output.o \
	configure_debug_output_mpi.o \
	assemble_hamiltonian_block.o \
	connect_mcp_files.o \
	open_mixing_output.o \
	diagonalize_hamiltonian_block_mpi.o \
	solve_hamiltonian_blocks_mpi.o \
	run_scf_iterations_mpi.o \
	rmcdhf_mpi_main.o

include ../../lib/mcdhf_common/legacy-rmcdhf.mk
