EXE=spin-angular
LIBRARIES="rangular_support spin_angular breit_angular_support core grasp_shared"
LAPACK=true
ISMPI=false
FILES="
rangular_reuse.f90
rangular_input.f90
read_calculation_options.f90
write_mcp_sparsity_summary.f90
compute_mcp_angular_coefficients.f90
configure_debug_output.f90
open_mcp_outputs.f90
rangular_main.f90
"
LEGACY_MAKE_RULES=../../lib/spin-angular_support/legacy-rangular.mk
. ../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT" || return
printf '%s\n' 'setup_fortran_modules(spin-angular)' >> "$CMAKELISTSTXT"
