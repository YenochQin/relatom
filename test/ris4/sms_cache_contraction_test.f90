! A closed s-p pair emits exactly one rank-one exchange coefficient.
program sms_cache_contraction_test
    use iso_fortran_env, only: real64, int64
    use grasp_parameters, only: max_orbitals, csf_angular_code_count
    use orbital_csf_basis, only: orbital_count, csf_count, orbital_kappa, orbital_two_j, csf_subshell_occupations
    use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use selected_level_indices, only: active_level_count
    use eigenstate_expansions, only: csf_mixing_coefficients
    use debug_output_settings, only: matrix_element_screening_cutoff, angular_debug_flags, angular_coefficient_debug_flag
    use log_factorial_table, only: initialize_log_factorial_table
    use open_isotope_shift_angular_cache_interface, only: two_body_cache_unit
    use isotope_fixed_groups, only: start_serial_groups, release_groups
    use isotope_shift_options, only: leading_sms_by_level, total_sms_by_level
    use open_isotope_shift_angular_cache_interface, only: create_angular_cache, reopen_angular_cache, next_sms_term
    use calculate_specific_mass_shift_interface, only: calculate_specific_mass_shift
    use read_specific_mass_shift_interface, only: read_specific_mass_shift
    implicit none (type, external)

    real(real64) :: v(max_orbitals,max_orbitals), corrected(max_orbitals,max_orbitals), coefficient
    integer :: column, row, a, b, c, d

    orbital_count = 2
    csf_count = 1
    active_level_count = 1
    loaded_csf_basis_id = repeat("a",64)
    orbital_kappa(:2) = [-1,1]
    orbital_two_j(:2) = 1
    allocate(csf_subshell_occupations(2,1), csf_subshell_quantum_codes(2,3,1), csf_angular_codes(csf_angular_code_count,1))
    csf_subshell_occupations = 2
    csf_subshell_quantum_codes = 0
    csf_subshell_quantum_codes(:,3,1) = 1
    csf_angular_codes = 1
    allocate(csf_mixing_coefficients(1))
    call start_serial_groups(1,0)
    csf_mixing_coefficients = 1.0_real64
    angular_debug_flags = .false.
    angular_coefficient_debug_flag = 0
    call initialize_log_factorial_table()

    ! Zero radial products suppress contraction but the angular cache must retain the term.
    v = 0.0_real64
    corrected = 0.0_real64
    leading_sms_by_level = 0.0_real64
    total_sms_by_level = 0.0_real64
    matrix_element_screening_cutoff = 1.0e-10_real64
    call create_angular_cache("sms-test",2,two_body_cache_unit)
    call calculate_specific_mass_shift(1,v,corrected)
    call check(0.0_real64)
    call reopen_angular_cache("sms-test",2,two_body_cache_unit)
    if (.not. next_sms_term(two_body_cache_unit,column,row,coefficient,a,b,c,d)) error stop "missing exchange term"
    if (any([column,row,a,b,c,d] /= [1,1,1,2,2,1])) error stop "exchange labels"
    if (.not. (coefficient < -matrix_element_screening_cutoff)) error stop "exchange sign"
    close(two_body_cache_unit)

    ! Reuse the saved angular term with V12*V21 = 6 and (5*3+7*2)/2 = 14.5.
    v(1,2) = 2.0_real64
    v(2,1) = 3.0_real64
    corrected(1,2) = 5.0_real64
    corrected(2,1) = 7.0_real64
    call reopen_angular_cache("sms-test",2,two_body_cache_unit)
    call read_specific_mass_shift(v,corrected)
    close(two_body_cache_unit,status="delete")
    call check(-coefficient)

    ! Move the cutoff by one representable value either side of the actual |V^1|.
    call check_cutoff(nearest(abs(coefficient),-1.0_real64),-coefficient)
    call check_cutoff(abs(coefficient),0.0_real64)
    call check_cutoff(nearest(abs(coefficient),1.0_real64),0.0_real64)
    call release_groups()
contains
    subroutine check_cutoff(cutoff,expected)
        real(real64), intent(in) :: cutoff,expected
        matrix_element_screening_cutoff = cutoff
        leading_sms_by_level = 0.0_real64
        total_sms_by_level = 0.0_real64
        call calculate_specific_mass_shift(0,v,corrected)
        call check(expected)
    end subroutine

    subroutine check(factor)
        real(real64), intent(in) :: factor
        if (transfer(leading_sms_by_level(1),0_int64) /= transfer(factor*6.0_real64,0_int64)) error stop "leading SMS"
        if (transfer(total_sms_by_level(1),0_int64) /= transfer(factor*14.5_real64,0_int64)) error stop "total SMS"
    end subroutine
end program sms_cache_contraction_test
