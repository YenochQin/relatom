! Holds the machine constants, unit conversions, and atomic state initialized by each process.
module atomic_calculation_state
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,   only:  max_radial_points
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    ! initialize_machine_constants uses DLAMCH for the exponent range and precision.
    ! The exp bounds are natural logs of the overflow and underflow thresholds.
    real(real64) :: maximum_decimal_exponent, maximum_exp_argument, minimum_exp_argument, machine_precision
    ! initialize_physical_constants supplies multiplicative conversions. The two energy factors
    ! give cm^-1 and eV per Hartree. The Einstein A factor gives s^-1 per atomic unit.
    real(real64) :: hartree_to_wavenumber_cm, hartree_to_ev, speed_of_light_cm_per_s, einstein_a_au_to_si, einstein_b_au_to_si
    ! Length in fm times femtometer_to_bohr gives Bohr. Mass in u divided by electron_mass_u gives electron masses.
    real(real64) :: femtometer_to_bohr, electron_mass_u
    ! Active nucleus and electron counts are set by input. A zero nuclear mass selects a static nucleus.
    integer :: ionic_charge, electron_count
    real(real64) :: nuclear_mass_in_electron_masses, nuclear_charge
    ! The transition loaders save the electron count for each basis as it is loaded.
    integer :: final_ionic_charge, final_electron_count
    real(real64) :: final_nuclear_mass_in_electron_masses, final_nuclear_charge
    integer :: initial_ionic_charge, initial_electron_count
    real(real64) :: initial_nuclear_mass_in_electron_masses, initial_nuclear_charge
    integer :: left_electron_count
    ! Calculation input selects c in atomic units, with vacuum_speed_of_light_au = 1/alpha as the default.
    real(real64) :: speed_of_light_au
    real(real64) :: proton_mass_u, bohr_radius_cm
    integer :: maximum_scf_iterations, orbital_updates_per_scf_iteration, minimum_radial_solver_iterations
    real(real64) :: working_tolerance
    ! SCF callers allocate the weight and selection arrays. Average-level weights are indexed by CSF.
    ! Extended-optimal-level weights are indexed by selected root and normalized during the SCF update.
    real(real64), pointer :: level_average_weights(:) => null(), requested_level_weights(:) => null()
    integer :: selected_level_count, highest_requested_level_index
    integer, allocatable :: requested_level_indices(:)
    real(real64) :: vacuum_speed_of_light_au, pi
    ! Radial-grid corrections for the current trial orbital's large and small equations.
    real(real64) :: large_deferred_correction(max_radial_points), small_deferred_correction(max_radial_points)
contains
    subroutine resize_requested_levels(new_size, used)
        integer, intent(in) :: new_size, used
        integer, allocatable :: resized(:)

        allocate(resized(new_size))
        if (used > 0) resized(:used) = requested_level_indices(:used)
        call move_alloc(resized, requested_level_indices)
    end subroutine resize_requested_levels
end module atomic_calculation_state
