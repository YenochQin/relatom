! Check production entry points before orthogonalization can hide an amplitude error.
program hydrogenic_limits
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use grasp_parameters, only: max_orbitals
    use atomic_calculation_state, only: nuclear_charge, electron_count, speed_of_light_au, working_tolerance, pi
    use scf_iteration_state, only: minimum_radial_solver_iterations
    use machine_constants, only: initialize_machine_constants
    use debug_output_settings, only: rmcdhf_debug_flags, general_debug_flags
    use radial_grid_state, only: radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
        radial_point_count, transformed_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_density_ratio_interface, only: radial_density_ratio
    use radial_wavefunctions, only: orbitals => current_radial_orbitals, allocate_radial_orbital_set
    use orbital_csf_basis, only: orbital_kappa, orbital_principal_n, orbital_symmetry_labels, orbital_energy_parameters
    use initial_orbital_selection, only: orbital_initialized
    use hydrogenic_screening, only: orbital_screening_constants
    use estimate_hydrogenic_orbitals_interface, only: estimate_hydrogenic_orbitals
    use scf_radial_potentials, only: large_exchange_source, small_exchange_source
    use radial_potential, only: orbital_y_potential
    use orbital_inversion_flags, only: suppress_radial_inversion
    use scf_iteration_state, only: radial_solution_methods, initial_lower_trial_energy_bound
    use estimate_orbital_energy_interface, only: estimate_orbital_energy
    use solve_radial_orbital_interface, only: solve_radial_orbital
    use radial_status, only: radial_issue
    use radial_dirac_workspace, only: trial_large_component, trial_small_component, trial_large_origin_parameter, &
        trial_orbital_last_grid_index
    implicit none (type, external)

    integer :: i, n, kappa, sample, last, status, unit, indices(max_orbitals), reversals, match, nodes, cases
    real(real64) :: origin, p, q, energy, scale, ratio
    logical :: failed
    type(radial_issue) :: issue
    character(len=1024) :: path

    call initialize_machine_constants()
    pi = acos(-1.0_real64)
    rmcdhf_debug_flags = .false.
    general_debug_flags = .false.
    nuclear_charge = 1.0_real64
    electron_count = 1
    speed_of_light_au = 137.035999_real64
    working_tolerance = 1.0e-12_real64
    minimum_radial_solver_iterations = 1
    radial_point_count = 590
    transformed_grid_step = 0.035_real64
    radial_derivative_over_radius = 0.0_real64
    call initialize_radial_stencil_weights()
    call allocate_radial_orbital_set(orbitals, 1, status)
    if (status /= 0) error stop "allocation"
    indices = 1
    orbital_screening_constants = 0.0_real64
    large_exchange_source = 0.0_real64
    small_exchange_source = 0.0_real64
    orbital_y_potential = 0.0_real64
    suppress_radial_inversion = .false.
    radial_solution_methods = 1
    call get_command_argument(1, path)
    open(newunit=unit, file=path, status="old", action="read")
    cases = 0
    do
        read(unit, *, iostat=status) n, kappa, sample, last, origin, p, q, energy
        if (is_iostat_end(status)) exit
        if (status /= 0) error stop "reference data"
        cases = cases+1
        scale = merge(1.0e-5_real64,2.0e-6_real64,n == 30)
        do i = 1, radial_point_count
            radial_grid(i) = scale*(exp(transformed_grid_step*(i-1))-1.0_real64)
            radial_grid_derivative(i) = radial_grid(i)+scale
        end do
        orbital_initialized = .false.
        orbital_principal_n(1) = n
        orbital_kappa(1) = kappa
        orbital_symmetry_labels(1) = "s"
        if (kappa == 1) orbital_symmetry_labels(1) = "p-"
        if (kappa == -2) orbital_symmetry_labels(1) = "p"
        if (kappa == -5) orbital_symmetry_labels(1) = "g"
        if (command_argument_count() > 1) working_tolerance = 100.0_real64
        call estimate_hydrogenic_orbitals(indices, 1, .false., 3)
        if (command_argument_count() > 1) stop
        if (.not. orbital_initialized(1)) error stop "missing estimate"
        call check(orbitals%large_components(:,1), orbitals%small_components(:,1), &
            orbitals%origin_parameters(1), orbitals%last_grid_index(1))

        ! The CI self-energy reference must give unit density ratio on the same spinor.
        ratio = radial_density_ratio(orbitals%large_components(:,1), orbitals%small_components(:,1), &
            orbitals%last_grid_index(1), n, kappa, nuclear_charge)
        if (.not. ieee_is_finite(ratio) .or. abs(ratio-1.0_real64) > 1.0e-12_real64) error stop "density ratio"

        ! Zero sources and a zero trial spinor give a nonpositive eigenvalue at the lower bound.
        call estimate_orbital_energy(1)
        orbital_energy_parameters(1) = initial_lower_trial_energy_bound
        orbitals%large_components = 0.0_real64
        orbitals%small_components = 0.0_real64
        orbitals%last_grid_index = radial_point_count
        reversals = 0
        call solve_radial_orbital(1, failed, reversals, match, nodes, .false., issue)
        if (failed .or. issue%stage /= "" .or. match /= 0) error stop "missed hydrogenic fallback"
        call check(trial_large_component, trial_small_component, trial_large_origin_parameter, trial_orbital_last_grid_index)
    end do
    close(unit)
    if (cases /= 12) error stop "incomplete reference"
contains
    subroutine check(large, small, coefficient, tail)
        real(real64), intent(in) :: large(:), small(:), coefficient
        integer, intent(in) :: tail
        real(real64) :: norm_squared, values(4), expected(4)
        integer :: count

        count = radial_point_count
        values = [coefficient, large(sample), small(sample), orbital_energy_parameters(1)]
        expected = [origin, p, q, energy]
        norm_squared = sum((large(:count)**2+small(:count)**2)*radial_grid_derivative(:count))*transformed_grid_step
        print *, n, kappa, tail, norm_squared, values/expected-1.0_real64
        if (.not. all(ieee_is_finite([values, norm_squared]))) error stop "nonfinite"
        if (tail /= last) error stop "tail index"
        if (any(abs(large(tail+1:count))+abs(small(tail+1:count)) > 0.0_real64)) error stop "tail data"
        if (any(abs(values-expected) > 1.0e-10_real64*abs(expected))) error stop "analytic samples"
        if (abs(norm_squared-1.0_real64) > 1.0e-10_real64) error stop "normalization"
    end subroutine check
end program hydrogenic_limits
