EXE=spin-angular_mpi
LIBRARIES="rangular_support spin_angular breit_angular_support mpi_module core grasp_shared"
LAPACK=true
ISMPI=true
FILES="
angular_sort_budget_mpi.f90
angular_parent_input.f90
rangular_mpi_input.f90
read_calculation_options.f90
write_mcp_sparsity_summary_mpi.f90
configure_debug_output.f90
configure_debug_output_mpi.f90
open_mcp_outputs_mpi.f90
compute_mcp_angular_coefficients_mpi.f90
rangular_mpi_main.f90
"
LEGACY_MAKE_RULES=../../lib/spin-angular_support/legacy-rangular.mk
. ../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT"
