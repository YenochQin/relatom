include ../../../lib/legacy-application.mk

ifeq ($(APP_NAME),spin-angular_mpi)
configure_debug_output_mpi.o: configure_debug_output.o
open_mcp_outputs_mpi.o: read_calculation_options.o
compute_mcp_angular_coefficients_mpi.o: angular_sort_budget_mpi.o write_mcp_sparsity_summary_mpi.o
else
rangular_input.o: rangular_reuse.o
open_mcp_outputs.o: read_calculation_options.o
compute_mcp_angular_coefficients.o: rangular_reuse.o write_mcp_sparsity_summary.o
endif
$(filter %_main.o,$(OBJS)): $(filter-out %_main.o,$(OBJS))
