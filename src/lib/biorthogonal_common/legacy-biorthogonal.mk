APP_RETIRED_MODULES = sort_biorthogonal_mcp_interface.mod invert_dense_submatrix_interface.mod \
	build_subshell_transformation_matrix_interface.mod
include ../../lib/legacy-application.mk

read_biorthogonal_mcp.o: read_state_mixing_coefficients.o transform_ci_coefficients.o
write_biorthogonal_mcp.o: open_biorthogonal_angular_cache.o
transform_ci_coefficients.o: apply_subshell_transfer.o
transform_orbital_sets.o: calculate_subshell_overlap.o
ifeq ($(APP_NAME),biorthtransform)
prepare_biorthogonal_mcp.o: load_merged_csf_basis.o read_biorthogonal_mcp.o write_biorthogonal_mcp.o
endif
$(APP_NAME)_main.o: $(filter-out $(APP_NAME)_main.o,$(OBJS))
