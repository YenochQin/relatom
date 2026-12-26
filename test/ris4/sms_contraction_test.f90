program sms_contraction_test
    use iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_positive_inf
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_invalid, &
        ieee_get_halting_mode, ieee_set_halting_mode
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count
    use eigenstate_expansions, only: csf_mixing_coefficients
    use isotope_shift_options, only: leading_sms_by_level, total_sms_by_level
    use sms_contraction, only: sms_pair_weights, contract_sms_term
    implicit none (type, external)

    type(sms_pair_weights) :: pair, full_pair, bounded_pair
    real(real64) :: v(max_orbitals,max_orbitals), corrected(max_orbitals,max_orbitals)
    real(real64) :: expected_leading(2), expected_total(2)
    logical :: invalid, stop_on_invalid

    csf_count = 2
    active_level_count = 2
    allocate(csf_mixing_coefficients(4), leading_sms_by_level(2), total_sms_by_level(2))
    csf_mixing_coefficients = [0.1_real64, 0.5_real64, -0.1_real64, 1.0_real64]
    leading_sms_by_level = 0.0_real64
    total_sms_by_level = 0.0_real64
    v = 0.0_real64
    corrected = 0.0_real64

    ! Both left-to-right products round differently from the MPI grouping.
    v(1,2) = 0.1_real64
    v(2,1) = 0.6_real64
    corrected(1,2) = 0.3_real64
    corrected(2,1) = 0.11_real64
    call contract_sms_term(pair, 1, 1, -0.7_real64, 1, 2, 2, 1, v, corrected)
    call check([0.00042_real64, 0.00042_real64], [0.0006685_real64, 0.0006685_real64])

    ! Changing only the row must refresh the weights. Repeated terms both count.
    leading_sms_by_level = 0.0_real64
    total_sms_by_level = 0.0_real64
    v(1,2) = 2.0_real64
    v(2,1) = 3.0_real64
    corrected(1,2) = 4.0_real64
    corrected(2,1) = 6.0_real64
    call contract_sms_term(pair, 1, 2, -0.5_real64, 1, 2, 2, 1, v, corrected)
    call contract_sms_term(pair, 1, 2, -0.5_real64, 1, 2, 2, 1, v, corrected)
    call check([0.1_real64,-0.2_real64]*6, [0.1_real64,-0.2_real64]*12)

    ! Changing only the column returns to diagonal weight. A zero leading
    ! product must not suppress a nonzero recoil contribution.
    leading_sms_by_level = 0.0_real64
    total_sms_by_level = 0.0_real64
    v(1,2) = 0.0_real64
    call contract_sms_term(pair, 2, 2, -0.5_real64, 1, 2, 2, 1, v, corrected)
    call contract_sms_term(pair, 2, 2, -0.5_real64, 1, 1, 1, 1, v, corrected)
    call check([0.0_real64,0.0_real64], [0.75_real64,3.0_real64])

    ! Each level has a single CSF block. Check signed zeros and reuse of
    ! consecutive weights against the full-level contraction.
    csf_mixing_coefficients = [-0.5_real64, 0.0_real64, 0.0_real64, 0.25_real64]
    leading_sms_by_level = 0.0_real64
    total_sms_by_level = 0.0_real64
    v(1,2) = 2.0_real64
    corrected(1,2) = -4.0_real64
    corrected(2,1) = -6.0_real64
    call contract_sms_term(full_pair, 2, 2, 0.5_real64, 1, 2, 2, 1, v, corrected)
    call contract_sms_term(full_pair, 2, 2, 0.5_real64, 1, 2, 2, 1, v, corrected)
    expected_leading = leading_sms_by_level
    expected_total = total_sms_by_level
    leading_sms_by_level = 0.0_real64
    total_sms_by_level = 0.0_real64
    call contract_sms_term(bounded_pair, 2, 2, 0.5_real64, 1, 2, 2, 1, v, corrected, [2, 2])
    call contract_sms_term(bounded_pair, 2, 2, 0.5_real64, 1, 2, 2, 1, v, corrected, [2, 2])
    call check(expected_leading, expected_total)

    ! A nonfinite term for the same pair needs weights for all levels,
    ! including the structural zeros whose products trigger IEEE invalid.
    ! Observe the expected 0 * Inf flag even under -ffpe-trap=invalid.
    ! Restore the caller's trap mode before testing ordinary terms.
    call ieee_get_halting_mode(ieee_invalid, stop_on_invalid)
    call ieee_set_halting_mode(ieee_invalid, .false.)
    v(1,2) = ieee_value(0.0_real64, ieee_positive_inf)
    call ieee_set_flag(ieee_invalid, .false.)
    call contract_sms_term(bounded_pair, 2, 2, 0.5_real64, 1, 2, 2, 1, v, corrected, [2, 2])
    call ieee_get_flag(ieee_invalid, invalid)
    if (.not. invalid) error stop "missing IEEE invalid flag"
    if (.not. ieee_is_nan(leading_sms_by_level(1)) .or. .not. ieee_is_nan(total_sms_by_level(1))) &
        error stop "nonfinite term did not use the full range"
    call ieee_set_flag(ieee_invalid, .false.)
    call ieee_set_halting_mode(ieee_invalid, stop_on_invalid)

    call check_distinct_labels()
    call check_emission_order()
    deallocate(csf_mixing_coefficients, leading_sms_by_level, total_sms_by_level)
contains
    subroutine check_distinct_labels()
        type(sms_pair_weights) :: weights

        ! (a,b,c,d) = (1,2,3,4). The reversed and crossed entries are zero.
        ! The radial factors are 2*(-3) and (5*(-3)+7*2)/2, respectively.
        v = 0.0_real64
        corrected = 0.0_real64
        v(1,3) = 2.0_real64
        v(2,4) = -3.0_real64
        corrected(1,3) = 5.0_real64
        corrected(2,4) = 7.0_real64
        csf_mixing_coefficients = [0.5_real64,0.25_real64,-0.5_real64,0.5_real64]
        leading_sms_by_level = 0.0_real64
        total_sms_by_level = 0.0_real64
        call contract_sms_term(weights,1,2,0.5_real64,1,2,3,4,v,corrected)
        call check([0.75_real64,-1.5_real64], [0.0625_real64,-0.125_real64])

        ! Exact cancellation of the recoil terms still leaves the leading update.
        corrected(1,3) = 6.0_real64
        corrected(2,4) = 9.0_real64
        call contract_sms_term(weights,1,2,0.5_real64,1,2,3,4,v,corrected)
        call check([1.5_real64,-3.0_real64], [0.0625_real64,-0.125_real64])

        ! An actual skip preserves negative zero even where adding +0 would change it.
        leading_sms_by_level = -0.0_real64
        total_sms_by_level = -0.0_real64
        call contract_sms_term(weights,1,2,-1.0_real64,3,4,1,2,v,corrected)
        call check([-0.0_real64,-0.0_real64], [-0.0_real64,-0.0_real64])
    end subroutine

    subroutine check_emission_order()
        type(sms_pair_weights) :: weights
        real(real64), parameter :: large = 2.0_real64**53

        ! With both radial factors equal to one, the middle unit rounds away.
        v(1,3) = 1.0_real64
        v(2,4) = 1.0_real64
        corrected = v
        csf_mixing_coefficients = [1.0_real64,0.0_real64,0.0_real64,1.0_real64]
        leading_sms_by_level = 0.0_real64
        total_sms_by_level = 0.0_real64
        call contract_sms_term(weights,1,1,-large,1,2,3,4,v,corrected,[1,1])
        call check([large,0.0_real64], [large,0.0_real64])
        call contract_sms_term(weights,1,1,-1.0_real64,1,2,3,4,v,corrected,[1,1])
        call check([large,0.0_real64], [large,0.0_real64])
        call contract_sms_term(weights,1,1,large,1,2,3,4,v,corrected,[1,1])
        call check([0.0_real64,0.0_real64], [0.0_real64,0.0_real64])
    end subroutine

    subroutine check(leading, total)
        real(real64), intent(in) :: leading(2), total(2)
        if (any(transfer(leading_sms_by_level,[0_int64]) /= transfer(leading,[0_int64]))) error stop "Leading SMS"
        if (any(transfer(total_sms_by_level,[0_int64]) /= transfer(total,[0_int64]))) error stop "Total SMS"
    end subroutine check
end program sms_contraction_test
