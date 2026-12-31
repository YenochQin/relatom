APP_RETIRED_MODULES = configure_debug_output_interface.mod configure_debug_output_mpi_interface.mod
include ../../../lib/legacy-application.mk

ifeq ($(APP_NAME),spin-angular_mpi)
angular_mpi_run.o: angular_parent_input.o rangular_mpi_input.o open_mcp_outputs_mpi.o
angular_sort_budget_mpi.o: angular_block_request.o
open_mcp_outputs_mpi.o: read_calculation_options.o
angular_mpi_block.o: angular_sort_budget_mpi.o write_mcp_sparsity_summary_mpi.o
compute_mcp_angular_coefficients_mpi.o: angular_mpi_block.o
else
angular_serial_run.o: rangular_input.o rangular_reuse.o open_mcp_outputs.o
open_mcp_outputs.o: read_calculation_options.o
rangular_reuse.o: angular_pair_cache.o
angular_serial_block.o: rangular_reuse.o write_mcp_sparsity_summary.o
compute_mcp_angular_coefficients.o: angular_serial_block.o
endif
$(filter %_main.o,$(OBJS)): $(filter-out %_main.o,$(OBJS))
