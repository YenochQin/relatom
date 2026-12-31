program radial_orbital_interpolation_contracts
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use atomic_calculation_state, only: working_tolerance
    use interpolate_final_orbital_interface, only: interpolate_final_orbital
    use interpolate_initial_orbital_interface, only: interpolate_initial_orbital
    use radial_grid_setup, only: initialize_radial_grid
    use radial_grid_state, only: radial_grid, radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
    use radial_orbital_interpolation, only: interpolate_radial_orbital
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals, &
        initial_radial_orbitals, final_radial_orbitals
    implicit none (type, external)

    integer, parameter :: target_points = 41
    procedure(interpolate_radial_orbital), pointer :: interpolate
    character(16) :: orbital_set, scenario
    integer :: last_full_grid_point, storage_status
    real(real64) :: norm_squared

    call get_command_argument(1, orbital_set)
    call get_command_argument(2, scenario)
    select case (orbital_set)
    case ("ordinary")
        interpolate => interpolate_radial_orbital
        last_full_grid_point = target_points
    case ("initial")
        interpolate => interpolate_initial_orbital
        last_full_grid_point = target_points - 1
    case ("final")
        interpolate => interpolate_final_orbital
        last_full_grid_point = target_points - 1
    case default
        error stop "Unknown orbital set"
    end select

    ! Invalid calls must stop before accessing any of the unallocated target storage.
    select case (scenario)
    case ("mismatch-large")
        call interpolate([0.0_real64], [0.0_real64, 0.1_real64], [0.0_real64, 0.5_real64], 1, norm_squared)
        error stop "Unexpected return from invalid interpolation"
    case ("mismatch-small")
        call interpolate([0.0_real64, 0.5_real64], [0.0_real64], [0.0_real64, 0.5_real64], 1, norm_squared)
        error stop "Unexpected return from invalid interpolation"
    case ("singleton")
        call interpolate([0.0_real64], [0.0_real64], [0.0_real64], 1, norm_squared)
        error stop "Unexpected return from invalid interpolation"
    case ("regular", "short", "short-support", "zero-norm", "nonfinite", "repeated-grid")
        radial_point_count = target_points
        radial_grid_scale = 0.01_real64
        transformed_grid_step = 0.05_real64
        asymptotic_grid_step = 0.0_real64
        working_tolerance = 1e-8_real64
        call initialize_radial_stencil_weights
        call initialize_radial_grid
    case default
        error stop "Unknown interpolation scenario"
    end select

    call allocate_radial_orbital_set(current_radial_orbitals, 1, storage_status)
    if (storage_status /= 0) error stop "Cannot allocate current orbitals"
    call allocate_radial_orbital_set(initial_radial_orbitals, 1, storage_status)
    if (storage_status /= 0) error stop "Cannot allocate initial orbitals"
    call allocate_radial_orbital_set(final_radial_orbitals, 1, storage_status)
    if (storage_status /= 0) error stop "Cannot allocate final orbitals"
    select case (scenario)
    case ("short-support")
        call interpolate(radial_grid(:2), radial_grid(:2), radial_grid(:2), 1, norm_squared)
    case ("zero-norm")
        call interpolate([0.0_real64, 0.0_real64], [0.0_real64, 0.0_real64], [0.0_real64, radial_grid(35)], 1, norm_squared)
    case ("nonfinite")
        call interpolate([0.0_real64, ieee_value(0.0_real64, ieee_quiet_nan)], radial_grid(:2), radial_grid(:2), 1, norm_squared)
    case ("repeated-grid")
        call interpolate(radial_grid(:2), radial_grid(:2), [0.0_real64, 0.0_real64], 1, norm_squared)
    case ("regular")
        call check_grid(radial_grid(:36), 36, 0.125_real64)
        call check_grid(radial_grid(:target_points:2), last_full_grid_point, 0.125_real64)
    case ("short")
        call check_grid([0.0_real64, radial_grid(35)], 35, 0.0_real64)
    end select
contains
    subroutine check_grid(source_grid, last_expected, small_fraction)
        real(real64), intent(in) :: source_grid(:), small_fraction
        integer, intent(in) :: last_expected

        call interpolate(source_grid, small_fraction*source_grid, source_grid, 1, norm_squared)
        select case (orbital_set)
        case ("ordinary")
            call check_result(current_radial_orbitals%large_components(:target_points,1), &
                current_radial_orbitals%small_components(:target_points,1), current_radial_orbitals%last_grid_index(1), &
                last_expected, small_fraction)
        case ("initial")
            call check_result(initial_radial_orbitals%large_components(:target_points,1), &
                initial_radial_orbitals%small_components(:target_points,1), &
                initial_radial_orbitals%last_grid_index(1), last_expected, small_fraction)
        case ("final")
            call check_result(final_radial_orbitals%large_components(:target_points,1), &
                final_radial_orbitals%small_components(:target_points,1), &
                final_radial_orbitals%last_grid_index(1), last_expected, small_fraction)
        end select
    end subroutine check_grid

    subroutine check_result(large_values, small_values, last_point, last_expected, small_fraction)
        real(real64), intent(in) :: large_values(:), small_values(:), small_fraction
        integer, intent(in) :: last_point, last_expected
        real(real64) :: expected_grid(target_points), tolerance

        if (last_point /= last_expected) error stop "Unexpected last radial point"
        if (.not.(norm_squared > 0.0_real64)) error stop "Invalid norm before normalization"
        expected_grid(:last_point) = radial_grid(:last_point)
        expected_grid(last_point+1:) = 0.0_real64
        tolerance = 128 * epsilon(1.0_real64) * maxval(expected_grid)
        if (any(abs(large_values*sqrt(norm_squared) - expected_grid) > tolerance)) error stop "Incorrect large component"
        if (any(abs(small_values*sqrt(norm_squared) - small_fraction*expected_grid) > tolerance)) &
            error stop "Incorrect small component"
        write(*, '(i0,*(1x,es26.17e3))') last_point, norm_squared, large_values, small_values
    end subroutine check_result
end program radial_orbital_interpolation_contracts
