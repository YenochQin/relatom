APP_NAME = mcdhf
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = rmcdhf_common wavefunction_quality davidson_eigensolver core grasp_shared
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	serial_mpi_context.o \
	assemble_orbital_potential_coefficients.o \
	load_csf_basis_data.o \
	configure_debug_output.o \
	assemble_hamiltonian_block.o \
	build_exchange_radial_potential.o \
	build_direct_radial_potential.o \
	check_orbital_damping.o \
	calculate_lagrange_multipliers.o \
	connect_mcp_files.o \
	open_mixing_output.o \
	build_orbital_potential.o \
	read_eol_level_weights.o \
	read_eol_average_options.o \
	read_scf_options.o \
	diagonalize_hamiltonian_block.o \
	solve_hamiltonian_blocks.o \
	update_scf_mixing.o \
	improve_orbital.o \
	run_scf_iterations.o \
	rmcdhf_main.o

include ../../lib/mcdhf_common/legacy-rmcdhf.mk
