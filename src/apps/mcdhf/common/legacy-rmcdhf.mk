ifeq ($(APP_NAME),mcdhf_mpi)
APP_RETIRED_MODULES := read_al_average_options_mpi_interface.mod write_hamiltonian_records_mpi_interface.mod
APP_EXTRA_CLEAN_FILES := read_al_average_options_mpi.o write_hamiltonian_records_mpi.o
else
APP_RETIRED_MODULES := read_al_average_options_interface.mod write_hamiltonian_records_interface.mod
APP_EXTRA_CLEAN_FILES := read_al_average_options.o write_hamiltonian_records.o
endif
include ../../../lib/legacy-application.mk

POTENTIAL_OBJECTS = assemble_orbital_potential_coefficients.o build_direct_radial_potential.o build_exchange_radial_potential.o
ifeq ($(APP_NAME),mcdhf_mpi)
mcp_density_contractions.o assemble_hamiltonian_block.o: rmcdhf_mcp_io.o
assemble_orbital_potential_coefficients.o: mcp_density_contractions.o
build_orbital_potential_mpi.o calculate_lagrange_multipliers_mpi.o: $(POTENTIAL_OBJECTS) rmcdhf_mcp_io.o
read_eol_average_options_mpi.o: read_eol_level_weights.o
read_scf_options_mpi.o: read_eol_average_options_mpi.o
scf_input.o: rmcdhf_mcp_io.o read_scf_options_mpi.o load_csf_basis_data_mpi.o connect_mcp_files.o open_mixing_output.o
improve_orbital_mpi.o: build_orbital_potential_mpi.o calculate_lagrange_multipliers_mpi.o check_orbital_damping.o rmcdhf_mcp_io.o
solve_hamiltonian_blocks_mpi.o: assemble_hamiltonian_block.o diagonalize_hamiltonian_block_mpi.o mcp_density_contractions.o
run_scf_iterations_mpi.o: scf_agreement.o improve_orbital_mpi.o calculate_lagrange_multipliers_mpi.o solve_hamiltonian_blocks_mpi.o update_scf_mixing_mpi.o
else
assemble_orbital_potential_coefficients.o connect_mcp_files.o diagonalize_hamiltonian_block.o update_scf_mixing.o: serial_mpi_context.o
build_orbital_potential.o calculate_lagrange_multipliers.o: $(POTENTIAL_OBJECTS)
read_eol_average_options.o: read_eol_level_weights.o
read_scf_options.o: read_eol_average_options.o serial_mpi_context.o
scf_input.o: read_scf_options.o load_csf_basis_data.o connect_mcp_files.o serial_mpi_context.o open_mixing_output.o
solve_hamiltonian_blocks.o: assemble_hamiltonian_block.o diagonalize_hamiltonian_block.o
improve_orbital.o: build_orbital_potential.o calculate_lagrange_multipliers.o check_orbital_damping.o solve_hamiltonian_blocks.o update_scf_mixing.o
run_scf_iterations.o: improve_orbital.o calculate_lagrange_multipliers.o solve_hamiltonian_blocks.o update_scf_mixing.o
endif
$(filter %_main.o,$(OBJS)): $(filter-out %_main.o,$(OBJS))
