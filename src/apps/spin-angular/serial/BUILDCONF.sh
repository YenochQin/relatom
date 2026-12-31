EXE=spin-angular
LIBRARIES="rangular_support angular_runtime relatom_base"
LAPACK=true
ISMPI=false
FILES="
angular_pair_cache.f90
rangular_reuse.f90
rangular_input.f90
read_calculation_options.f90
write_mcp_sparsity_summary.f90
angular_serial_block.f90
compute_mcp_angular_coefficients.f90
open_mcp_outputs.f90
angular_serial_run.f90
rangular_main.f90
"
LEGACY_MAKE_RULES=../common/legacy-rangular.mk
. ../../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT" || return
printf '%s\n' 'setup_fortran_modules(spin-angular)' >> "$CMAKELISTSTXT"
printf '%s\n' 'retire_fortran_modules("spin-angular" configure_debug_output_interface)' >> "$CMAKELISTSTXT"
