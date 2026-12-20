program isotope_output_rank_test
    use iso_fortran_env, only: int64, real64
    use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
    use angular_coefficient_buffer_state, only: labels => angular_coefficient_labels, &
        values => angular_coefficients, terms => angular_coefficient_count, angular_buffer_capacity
    use closed_shell_mcp, only: calculate_closed_shell_mcp, calculate_rank_one_closed_shell_mcp
    use csf_pair_angular_state, only: core_orbital_indices, peel_orbital_indices, bra_occupations
    use debug_output_settings, only: angular_coefficient_debug_flag
    use log_factorial_table, only: initialize_log_factorial_table
    use mcp_coefficient_output, only: buffer_mcp_coefficient
    use orbital_csf_basis, only: orbital_kappa
    implicit none (type, external)

    integer :: initial_capacity, i
    angular_coefficient_debug_flag = 0
    call initialize_log_factorial_table()
    call manage_angular_coefficient_buffer(1)
    initial_capacity = angular_buffer_capacity
    terms = 0
    do i = 1, initial_capacity+1
        call buffer_mcp_coefficient(1,1,1,2,2,1,0,1.0_real64,output_rank=2)
    end do
    if (terms /= 0 .or. angular_buffer_capacity /= initial_capacity) error stop "excluded rank consumed buffer"
    call buffer_mcp_coefficient(1,1,1,2,2,1,2,0.5_real64,output_rank=2)
    call buffer_mcp_coefficient(1,1,1,2,2,1,2,0.5_real64,output_rank=2)
    call buffer_mcp_coefficient(1,1,1,2,2,1,0,1.0_real64)
    if (terms /= 3 .or. any(labels(5,:3) /= [2,2,0])) error stop "repeated term or default rank"

    ! A closed p3/2 and a d5/2 shell allow exchange at both ranks 1 and 3.
    orbital_kappa(:3) = [-2,-3,-3]
    bra_occupations(:3) = [4,6,1]
    core_orbital_indices(:2) = [1,2]
    peel_orbital_indices(1) = 3
    call compare_callback(2,2)
    call compare_callback(1,1)
    terms = 0
    call calculate_rank_one_closed_shell_mcp(1,1,1,2,1)
    if (terms /= 0) error stop "equivalent closed shell emitted an odd rank"
    ! Opposite signs can shift the exchange minimum from 0 to 1,
    ! or from 1 to 2. Equal signs with equal |kappa| give only even ranks.
    orbital_kappa(:2) = [-2,2]
    bra_occupations(2) = 4
    call compare_callback(2,2)
    orbital_kappa(:2) = [-2,3]
    terms = 0
    call calculate_rank_one_closed_shell_mcp(1,1,2,2,1)
    if (terms /= 0) error stop "exchange minimum above one"
    orbital_kappa(2) = -2
    call calculate_rank_one_closed_shell_mcp(1,1,2,2,1)
    if (terms /= 0) error stop "even exchange sequence"

    call check_recoupling()
    call manage_angular_coefficient_buffer(3)
contains
    subroutine compare_callback(position,selector)
        integer, intent(in) :: position,selector
        integer :: expected(6)
        integer(int64) :: bits

        terms = 0
        call calculate_closed_shell_mcp(1,1,position,selector,1)
        if (terms /= 3 .or. any(labels(5,:3) /= [0,1,3])) error stop "full closed-shell sequence"
        expected = labels(:,2)
        bits = transfer(values(2),0_int64)
        terms = 0
        call calculate_rank_one_closed_shell_mcp(1,1,position,selector,1)
        if (terms /= 1 .or. any(labels(:,1) /= expected)) error stop "closed-shell labels"
        if (transfer(values(1),0_int64) /= bits) error stop "closed-shell coefficient"
    end subroutine

    subroutine check_recoupling()
        use grasp_parameters, only: csf_total_j_slot, csf_parity_slot, csf_angular_code_count
        use orbital_csf_basis, only: orbital_count, csf_count, orbital_l, orbital_two_j, orbital_principal_n, &
            csf_subshell_occupations
        use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        integer :: column, row, rank, item, retained, full_count
        integer, allocatable :: full_labels(:,:)
        integer(int64), allocatable :: full_bits(:)

        ! J=2 pair transfer p3/2^2 -> d5/2^2 and diagonal p3/2 d5/2 exchange.
        orbital_count = 2
        csf_count = 3
        orbital_kappa(:2) = [-2,-3]
        orbital_l(:2) = [1,2]
        orbital_two_j(:2) = [3,5]
        orbital_principal_n(:2) = [2,3]
        allocate(csf_subshell_occupations(2,3),csf_subshell_quantum_codes(2,3,3),csf_angular_codes(csf_angular_code_count,3))
        csf_subshell_occupations = reshape([2,0,0,2,1,1],[2,3])
        csf_subshell_quantum_codes = 0
        csf_subshell_quantum_codes(:,1,:) = csf_subshell_occupations
        csf_subshell_quantum_codes(:,3,:) = reshape([5,1,1,5,4,6],[2,3])
        csf_angular_codes = 0
        csf_angular_codes(1,:) = [5,1,4]
        csf_angular_codes(2,:) = 5
        csf_angular_codes(csf_total_j_slot,:) = 5
        csf_angular_codes(csf_parity_slot,:) = [1,1,-1]
        do column = 1,3,2
            row = min(column+1,3)
            terms = 0
            call calculate_two_electron_angular_coefficients(column,row,calculate_closed_shell_mcp,0,1)
            full_count = terms
            full_labels = labels(:,:full_count)
            full_bits = transfer(values(:full_count),[0_int64])
            do rank = 1,3,2
                terms = 0
                call calculate_two_electron_angular_coefficients(column,row,calculate_closed_shell_mcp,0,1,output_rank=rank)
                retained = 0
                do item = 1,full_count
                    if (full_labels(5,item) /= rank) cycle
                    retained = retained+1
                    if (retained > terms) error stop "missing final rank"
                    if (any(labels(:,retained) /= full_labels(:,item))) error stop "recoupled labels"
                    if (transfer(values(retained),0_int64) /= full_bits(item)) error stop "recoupled coefficient"
                end do
                if (retained == 0 .or. retained /= terms) error stop "recoupling coverage"
            end do
        end do
    end subroutine
end program isotope_output_rank_test
