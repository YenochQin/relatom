! Holds the machine constants and atomic state initialized by each process.
module atomic_calculation_state
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    ! Compatibility imports for callers that previously read the initialized state.
    use atomic_unit_conversions, only: hartree_to_wavenumber_cm, hartree_to_ev, einstein_a_au_to_si, &
        einstein_b_au_to_si, femtometer_to_bohr
    use mathematical_constants, only: pi
    use physical_constants, only: bohr_radius_cm, electron_mass_u, proton_mass_u, speed_of_light_cm_per_s, &
        vacuum_speed_of_light_au
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    ! initialize_machine_constants uses DLAMCH for the exponent range and precision.
    ! The exp bounds are natural logs of the overflow and underflow thresholds.
    real(real64) :: maximum_decimal_exponent, maximum_exp_argument, minimum_exp_argument, machine_precision
    ! Active nucleus and electron counts are set by input. A zero nuclear mass selects a static nucleus.
    integer :: ionic_charge, electron_count
    real(real64) :: nuclear_mass_in_electron_masses, nuclear_charge
    ! The transition loaders save the electron count for each basis as it is loaded.
    integer :: final_ionic_charge, final_electron_count
    real(real64) :: final_nuclear_mass_in_electron_masses, final_nuclear_charge
    integer :: initial_ionic_charge, initial_electron_count
    real(real64) :: initial_nuclear_mass_in_electron_masses, initial_nuclear_charge
    integer :: left_electron_count
    real(real64) :: working_tolerance
    integer :: selected_level_count
    integer, allocatable :: requested_level_indices(:)
contains
    subroutine resize_requested_levels(new_size, used)
        integer, intent(in) :: new_size, used
        integer, allocatable :: resized(:)

        allocate(resized(new_size))
        if (used > 0) resized(:used) = requested_level_indices(:used)
        call move_alloc(resized, requested_level_indices)
    end subroutine resize_requested_levels
end module atomic_calculation_state
