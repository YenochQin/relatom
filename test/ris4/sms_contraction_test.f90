program sms_contraction_test
    use iso_fortran_env, only: real64, int64
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count
    use eigenstate_expansions, only: csf_mixing_coefficients
    use isotope_shift_options, only: leading_sms_by_level, total_sms_by_level
    use sms_contraction, only: sms_pair_weights, contract_sms_term
    implicit none (type, external)

    type(sms_pair_weights) :: pair
    real(real64) :: v(max_orbitals,max_orbitals), corrected(max_orbitals,max_orbitals)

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
    deallocate(csf_mixing_coefficients, leading_sms_by_level, total_sms_by_level)
contains
    subroutine check(leading, total)
        real(real64), intent(in) :: leading(2), total(2)
        if (any(transfer(leading_sms_by_level,[0_int64]) /= transfer(leading,[0_int64]))) error stop "Leading SMS"
        if (any(transfer(total_sms_by_level,[0_int64]) /= transfer(total,[0_int64]))) error stop "Total SMS"
    end subroutine check
end program sms_contraction_test
