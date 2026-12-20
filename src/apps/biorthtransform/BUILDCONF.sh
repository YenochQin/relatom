EXE=biorthtransform
LIBRARIES="biorthogonal_common spin_angular breit_angular_support core grasp_shared"
LAPACK=true
ISMPI=false
FILES="
open_biorthogonal_angular_cache.f90
calculate_orbital_overlap_matrix.f90
select_biorthogonal_symmetries.f90
read_state_mixing_coefficients.f90
calculate_subshell_overlap.f90
prepare_biorthogonal_subshells.f90
read_biorthogonal_mcp.f90
write_biorthogonal_mcp.f90
configure_radial_grid.f90
load_merged_csf_basis.f90
apply_subshell_transfer.f90
prepare_biorthogonal_mcp.f90
transform_ci_coefficients.f90
transform_orbital_sets.f90
biorthtransform_main.f90
"
LEGACY_MAKE_RULES=../../lib/biorthogonal_common/legacy-biorthogonal.mk
. ../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT"
