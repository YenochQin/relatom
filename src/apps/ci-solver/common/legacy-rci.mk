# Retain the existing RCI overrides for callers of these Makefiles.
ifneq ($(origin RCI_MODULE_ROOT),undefined)
GRASP_MODULE_ROOT ?= $(RCI_MODULE_ROOT)
endif
ifneq ($(origin RCI_SYSTEM_LIBS),undefined)
GRASP_SYSTEM_LIBS ?= $(RCI_SYSTEM_LIBS)
endif

# Link the filtered RCI collector explicitly, ahead of the fallback in the Breit library.
APP_EXTRA_OBJECTS = rci_breit_collector.o
APP_RETIRED_MODULES = lookup_slater_integral_interface.mod
ifeq ($(APP_NAME),ci-solver)
APP_RETIRED_MODULES += electron_screening_factor_interface.mod
APP_EXTRA_CLEAN_FILES += electron_screening_factor.o
endif
RCI_COLLECTOR_SOURCE = ../common/collect_breit_angular_coefficient.f90
include ../../../lib/legacy-application.mk

rci_breit_collector.o: $(RCI_COLLECTOR_SOURCE)
	$(APP_FC) -c $(APP_FFLAGS) $(FC_MODULES) -o "$@" "$(RCI_COLLECTOR_SOURCE)"

diagonalize_hamiltonian_block.o: ci_block_solution.o
ci_block_solution.o: initialize_dense_eigenvectors.o initialize_sparse_eigenvectors.o \
	multiply_restart_hamiltonian.o multiply_sparse_hamiltonian.o
connect_ci_restart_file.o: read_ci_options.o read_ci_restart.o
solve_hamiltonian_blocks.o: assemble_ci_matrix.o assemble_ci_matrix_from_restart.o \
	diagonalize_hamiltonian_block.o tabulate_self_energy_integrals.o
assemble_ci_matrix.o: ci_assembly.o assemble_ci_matrix_from_restart.o
ci_assembly.o: assemble_hamiltonian_block.o

ifeq ($(APP_NAME),ci-solver_mpi)
open_mixing_output_mpi.o: read_ci_mixing_coefficients_mpi.o
else
open_mixing_output.o: read_ci_mixing_coefficients.o
endif
$(filter %_main.o,$(OBJS)): $(filter-out %_main.o,$(OBJS))
