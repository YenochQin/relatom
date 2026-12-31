EXE=spin-angular_mpi
LIBRARIES="rangular_support angular_mpi_runtime angular_runtime relatom_base"
LAPACK=true
ISMPI=true
FILES="
angular_block_request.f90
angular_sort_budget_mpi.f90
angular_parent_input.f90
rangular_mpi_input.f90
read_calculation_options.f90
write_mcp_sparsity_summary_mpi.f90
open_mcp_outputs_mpi.f90
angular_mpi_block.f90
compute_mcp_angular_coefficients_mpi.f90
angular_mpi_run.f90
rangular_mpi_main.f90
"
LEGACY_MAKE_RULES=../common/legacy-rangular.mk
. ../../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT" || return
printf '%s\n' 'retire_fortran_modules("spin-angular_mpi" configure_debug_output_interface configure_debug_output_mpi_interface)' >> "$CMAKELISTSTXT"
