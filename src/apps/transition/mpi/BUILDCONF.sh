EXE=transition_mpi
LIBRARIES="transition_common davidson_eigensolver spin_angular breit_angular_support mpi_module core relatom_base"
LAPACK=true
ISMPI=true
FILES="
calculate_biorthogonal_overlap.f90
read_multipole_options.f90
read_transition_options.f90
load_initial_transition_basis.f90
load_final_transition_basis.f90
merge_transition_basis_records.f90
merge_transition_csf_bases.f90
transition_mpi_coordination.f90
rtransition_mpi_main.f90

# Not referenced in the original makefile
#load_csf_basis_data.f90 load_csf_basis_data_interface.f90
"
LEGACY_MAKE_RULES=../common/legacy-transition.mk
. ../../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT"
