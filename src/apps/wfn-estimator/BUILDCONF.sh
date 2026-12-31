EXE=wfn-estimator
LIBRARIES="spin_angular core relatom_base"
LAPACK=true
FILES="
hydrogenic_screening.f90
initial_orbital_selection.f90
initial_orbital_source.f90
wfn_estimator_input.f90
integrate_radial_tail.f90
integrate_homogeneous_radial_segment.f90
solve_homogeneous_radial_equation.f90
estimate_hydrogenic_orbitals.f90
estimate_from_saved_orbitals.f90
estimate_thomas_fermi_orbitals.f90
thomas_fermi_screening.f90
build_thomas_fermi_potential.f90
print_uninitialized_orbitals.f90
set_hydrogenic_screening.f90
open_summary_file.f90
write_input_summary.f90
write_initial_wavefunction_summary.f90
write_initial_radial_wavefunctions.f90
generate_initial_radial_wavefunctions.f90
read_calculation_options.f90
wfn_estimator_run.f90
wfn_estimator_main.f90
"
generate-cmakelists > "$CMAKELISTSTXT" || return
cat >> "$CMAKELISTSTXT" <<'CMAKE'

# Keep the header parser and discard the unused Parquet code in the Rust archive.
include(CheckLinkerFlag)
if(APPLE)
    set(rwfnestimate_dead_strip "LINKER:-dead_strip")
else()
    set(rwfnestimate_dead_strip "LINKER:--gc-sections")
endif()
check_linker_flag(Fortran "${rwfnestimate_dead_strip}" GRASP_RWFNESTIMATE_DEAD_STRIP)
if(GRASP_RWFNESTIMATE_DEAD_STRIP)
    target_link_options(wfn-estimator PRIVATE "${rwfnestimate_dead_strip}")
endif()
CMAKE

# Make links static archives directly, including spin_angular's Breit dependency.
LIBRARIES="spin_angular breit_angular_support core relatom_base"
LEGACY_MAKE_RULES=../../lib/legacy-application.mk
. ../../lib/generate_legacy_makefile.sh || return
cat >> "$MAKEFILE" <<'MAKE'

ifeq ($(shell uname -s),Darwin)
APP_LDFLAGS += -Wl,-dead_strip
else ifeq ($(shell uname -s),Linux)
APP_LDFLAGS += -Wl,--gc-sections
endif

set_hydrogenic_screening.o estimate_hydrogenic_orbitals.o: hydrogenic_screening.o
estimate_hydrogenic_orbitals.o estimate_from_saved_orbitals.o estimate_thomas_fermi_orbitals.o: initial_orbital_selection.o initial_orbital_source.o
generate_initial_radial_wavefunctions.o: initial_orbital_selection.o initial_orbital_source.o
print_uninitialized_orbitals.o: initial_orbital_selection.o
write_initial_wavefunction_summary.o: initial_orbital_source.o
solve_homogeneous_radial_equation.o: integrate_homogeneous_radial_segment.o integrate_radial_tail.o
estimate_thomas_fermi_orbitals.o: solve_homogeneous_radial_equation.o
generate_initial_radial_wavefunctions.o: build_thomas_fermi_potential.o print_uninitialized_orbitals.o \
    estimate_from_saved_orbitals.o estimate_thomas_fermi_orbitals.o estimate_hydrogenic_orbitals.o \
    write_initial_wavefunction_summary.o
wfn_estimator_main.o: $(filter-out wfn_estimator_main.o,$(OBJS))
MAKE
