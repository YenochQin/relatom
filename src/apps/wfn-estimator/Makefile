APP_NAME = wfn-estimator
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = spin_angular breit_angular_support core relatom_base
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	hydrogenic_screening.o \
	initial_orbital_selection.o \
	initial_orbital_source.o \
	wfn_estimator_input.o \
	integrate_radial_tail.o \
	integrate_homogeneous_radial_segment.o \
	solve_homogeneous_radial_equation.o \
	estimate_hydrogenic_orbitals.o \
	estimate_from_saved_orbitals.o \
	estimate_thomas_fermi_orbitals.o \
	build_thomas_fermi_potential.o \
	print_uninitialized_orbitals.o \
	set_hydrogenic_screening.o \
	thomas_fermi_screening.o \
	open_summary_file.o \
	write_input_summary.o \
	write_initial_wavefunction_summary.o \
	write_initial_radial_wavefunctions.o \
	generate_initial_radial_wavefunctions.o \
	read_calculation_options.o \
	wfn_estimator_run.o \
	wfn_estimator_main.o

include ../../lib/legacy-application.mk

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
build_thomas_fermi_potential.o: thomas_fermi_screening.o
wfn_estimator_run.o: $(filter-out wfn_estimator_main.o wfn_estimator_run.o,$(OBJS))
wfn_estimator_main.o: wfn_estimator_run.o
