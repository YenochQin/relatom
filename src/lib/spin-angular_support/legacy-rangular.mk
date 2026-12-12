include ../../lib/legacy-application.mk

ifeq ($(APP_NAME),spin-angular_mpi)
configure_debug_output_mpi.o: configure_debug_output.o
open_mcp_outputs_mpi.o: connect_mcp_files.o read_calculation_options.o
write_mcp_sparsity.o: write_mcp_sparsity_summary_mpi.o native_lbl_reuse.o
sort_mcp_coefficients.o: native_lbl_reuse.o
compute_mcp_angular_coefficients_mpi.o: sort_mcp_coefficients.o write_mcp_sparsity.o write_mcp_sparsity_summary_mpi.o
else
rangular_input.o: rangular_reuse.o
open_mcp_outputs.o: connect_mcp_files.o read_calculation_options.o
write_mcp_sparsity.o: write_mcp_sparsity_summary.o
compute_mcp_angular_coefficients.o: open_temporary_mcp_channels.o rangular_reuse.o sort_mcp_coefficients.o \
	sort_mcp_coefficients_in_memory.o try_allocate_sort_buffers.o write_mcp_sparsity.o write_mcp_sparsity_summary.o
endif
$(filter %_main.o,$(OBJS)): $(filter-out %_main.o,$(OBJS))
