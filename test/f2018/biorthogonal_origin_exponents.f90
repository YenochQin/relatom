program check_biorthogonal_origin_exponents
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use atomic_calculation_state, only: nuclear_charge, speed_of_light_au, working_tolerance
    use biorthogonal_final_wavefunction_input, only: read_final_radial_wavefunctions
    use biorthogonal_initial_wavefunction_input, only: read_initial_radial_wavefunctions
    use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count, initial_orbital_kappa, final_orbital_kappa, &
        initial_orbital_principal_n, final_orbital_principal_n, initial_orbital_symmetry_labels, final_orbital_symmetry_labels, &
        initial_orbital_origin_exponents, final_orbital_origin_exponents
    use biorthogonal_subshell_layout, only: kappa_group_count, initial_orbital_counts_by_group, final_orbital_counts_by_group, &
        initial_orbitals_by_group, final_orbitals_by_group
    use calculation_state_files, only: state_files
    use debug_output_settings, only: rmcdhf_debug_flags
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count
    use orbital_csf_basis, only: current_orbital_count => orbital_count, orbital_kappa, orbital_principal_n
    use radial_grid_setup, only: initialize_radial_grid
    use radial_grid_state, only: radial_grid, radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunction_format, only: open_wavefunction_input, write_radial_orbital_set
    use radial_wavefunction_records, only: read_radial_wavefunction_records
    use radial_wavefunctions, only: radial_orbital_set, allocate_radial_orbital_set, current_radial_orbitals, &
        initial_radial_orbitals, final_radial_orbitals
    use transition_final_wavefunction_input, only: read_transition_final_orbitals => read_final_radial_wavefunctions
    use transition_initial_wavefunction_input, only: read_transition_initial_orbitals => read_initial_radial_wavefunctions
    use transformed_wavefunction_output, only: write_transformed_radial_wavefunctions
    implicit none (type, external)

    integer, parameter :: orbital_count = 2, source_points = 24
    integer, parameter :: principal_n(orbital_count) = [1, 3], kappa(orbital_count) = [-1, 2]
    integer, parameter :: point_counts(orbital_count) = [source_points, source_points-4]
    real(real64), parameter :: origins(orbital_count) = [1.0_real64, 2.0_real64]
    integer, parameter :: final_points = source_points-6
    real(real64), parameter :: final_origin = 4.0_real64
    real(real64) :: large_components(source_points,orbital_count), expected(orbital_count)
    type(radial_orbital_set) :: expected_initial, expected_final, expected_current
    type(state_files) :: paths(2)
    integer :: unit, model, storage_status

    rmcdhf_debug_flags = .false.
    nuclear_charge = 20.0_real64
    speed_of_light_au = 137.0_real64
    working_tolerance = 1.0e-8_real64
    radial_point_count = 40
    radial_grid_scale = 0.01_real64
    transformed_grid_step = 0.05_real64
    asymptotic_grid_step = 0.0_real64
    call initialize_radial_stencil_weights
    call initialize_radial_grid
    large_components(:,1) = radial_grid(:source_points)
    large_components(:,2) = radial_grid(:source_points)**2
    open(newunit=unit, file="origin.wfn", access="stream", form="unformatted", status="replace")
    call write_radial_orbital_set(unit, orbital_count, principal_n, kappa, [-1.0_real64, -0.5_real64], &
        point_counts, origins, &
        large_components, 0.1_real64*large_components, radial_grid(:source_points))
    close(unit)
    ! Read one file in basis order and the other in reverse record order.
    open(newunit=unit, file="reverse.wfn", access="stream", form="unformatted", status="replace")
    call write_radial_orbital_set(unit, orbital_count, principal_n(2:1:-1), kappa(2:1:-1), [-0.5_real64, -1.0_real64], &
        [final_points, source_points], [final_origin, origins(1)], &
        large_components(:,2:1:-1), 0.1_real64*large_components(:,2:1:-1), radial_grid(:source_points))
    close(unit)

    initial_orbital_count = orbital_count
    final_orbital_count = 1
    initial_orbital_kappa(:orbital_count) = kappa
    final_orbital_kappa(1) = kappa(2)
    initial_orbital_principal_n(:orbital_count) = principal_n
    final_orbital_principal_n(1) = principal_n(2)
    initial_orbital_symmetry_labels(:orbital_count) = ["s ", "d-"]
    final_orbital_symmetry_labels(1) = "d-"
    kappa_group_count = orbital_count
    initial_orbital_counts_by_group(:kappa_group_count) = 1
    final_orbital_counts_by_group(:kappa_group_count) = [0, 1]
    initial_orbitals_by_group(:kappa_group_count,1) = [1, 2]
    final_orbitals_by_group(2,1) = 1

    do model = 0, 2, 2
        nuclear_model_parameter_count = model
        expected = real(abs(kappa), real64)
        if (model == 0) expected = sqrt(expected**2 - (nuclear_charge/speed_of_light_au)**2)
        call read_initial_radial_wavefunctions("origin", 0)
        expected_initial = initial_radial_orbitals
        call read_final_radial_wavefunctions("reverse", 0)
        call check_orbitals(initial_radial_orbitals, expected_initial)
        if (any(transfer(initial_orbital_origin_exponents(:orbital_count), [0_int64]) /= transfer(expected, [0_int64]))) &
            error stop "Incorrect initial exponents"
        if (transfer(final_orbital_origin_exponents(1), 0_int64) /= transfer(expected(2), 0_int64)) &
            error stop "Incorrect final exponent"
        ! The input amplitudes are unnormalized. The origin must acquire the
        ! same factor as a nonzero tabulated value of the same orbital.
        expected = origins * initial_radial_orbitals%large_components(2,:) / large_components(2,:)
        if (any(abs(initial_radial_orbitals%origin_parameters / expected - 1) > 8*epsilon(1.0_real64))) &
            error stop "Incorrect initial origins"
        expected(1) = final_origin * final_radial_orbitals%large_components(2,1) / large_components(2,2)
        if (abs(final_radial_orbitals%origin_parameters(1) / expected(1) - 1) > 8*epsilon(1.0_real64)) &
            error stop "Incorrect final origin"
        if (any(initial_radial_orbitals%last_grid_index /= point_counts)) error stop "Incorrect initial extent"
        if (any(final_radial_orbitals%last_grid_index /= [final_points])) error stop "Incorrect final extent"
    end do
    expected_final = final_radial_orbitals

    paths(1)%orbitals = "roundtrip-initial.wfn"
    paths(2)%orbitals = "roundtrip-final.wfn"
    call write_transformed_radial_wavefunctions(paths)
    deallocate(initial_radial_orbitals, final_radial_orbitals)
    call read_transition_final_orbitals(paths(2)%orbitals, report_progress=.false.)
    call read_transition_initial_orbitals(paths(1)%orbitals, report_progress=.false.)
    call check_orbitals(initial_radial_orbitals, expected_initial)
    call check_orbitals(final_radial_orbitals, expected_final)

    current_orbital_count = orbital_count
    orbital_kappa(:orbital_count) = kappa
    orbital_principal_n(:orbital_count) = principal_n
    call read_current_orbitals("origin.wfn", 0)
    expected_current = current_radial_orbitals
    call read_current_orbitals("origin.wfn", 0)
    call check_orbitals(current_radial_orbitals, expected_current)
    call read_current_orbitals(paths(2)%orbitals, 1)
    if (allocated(current_radial_orbitals)) error stop "Failed current-state read retained a partial set"
    call read_current_orbitals("origin.wfn", 0)
    call check_orbitals(current_radial_orbitals, expected_current)
    call check_orbitals(final_radial_orbitals, expected_final)

    call allocate_radial_orbital_set(final_radial_orbitals, -1, storage_status)
    if (storage_status == 0 .or. allocated(final_radial_orbitals)) error stop "Invalid size did not release final set"
    call check_orbitals(initial_radial_orbitals, expected_initial)
    deallocate(current_radial_orbitals, initial_radial_orbitals)

contains

    subroutine read_current_orbitals(path, expected_status)
        character(*), intent(in) :: path
        integer, intent(in) :: expected_status
        integer :: input_unit, status

        call open_wavefunction_input(input_unit, path, status)
        if (status /= 0) error stop "Cannot open current orbital fixture"
        call read_radial_wavefunction_records(input_unit, status)
        close(input_unit)
        if (status /= expected_status) error stop "Unexpected current-orbital read status"
    end subroutine read_current_orbitals

    subroutine check_orbitals(actual, expected_set)
        type(radial_orbital_set), intent(in) :: actual, expected_set

        if (any(shape(actual%large_components) /= shape(expected_set%large_components)) .or. &
            any(shape(actual%small_components) /= shape(expected_set%small_components))) error stop "Incorrect radial shape"
        if (any(actual%last_grid_index /= expected_set%last_grid_index)) error stop "Changed last indices"
        if (any(transfer(actual%origin_parameters, [0_int64]) /= transfer(expected_set%origin_parameters, [0_int64]))) &
            error stop "Changed origin parameters"
        if (any(transfer(actual%large_components, [0_int64]) /= transfer(expected_set%large_components, [0_int64]))) &
            error stop "Changed large radial components"
        if (any(transfer(actual%small_components, [0_int64]) /= transfer(expected_set%small_components, [0_int64]))) &
            error stop "Changed small radial components"
    end subroutine check_orbitals
end program check_biorthogonal_origin_exponents
