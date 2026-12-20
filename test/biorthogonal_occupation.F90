program biorthogonal_occupation
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
    use biorthogonal_occupations, only: apply_occupation_factor, occupation_table, prepare_occupations
    use transition_basis_blocks, only: transition_block_count, cumulative_csf_counts
    use biorthogonal_subshell_layout, only: kappa_by_group, kappa_group_count, initial_orbitals_by_group, &
        final_orbitals_by_group, initial_core_counts_by_group, final_core_counts_by_group, &
        initial_orbital_counts_by_group, final_orbital_counts_by_group
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa, csf_subshell_occupations
    use biorthogonal_transition_selection, only: restrict_j_symmetries_flag, selected_initial_two_j_plus_one, &
        selected_initial_j_count, selected_final_two_j_plus_one, selected_final_j_count
    use csf_coupling_data, only: csf_angular_codes, csf_total_j_slot
#ifdef TEST_MPI
    use mpi_f08, only: mpi_init, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_finalize, mpi_allreduce, &
        mpi_double_precision, mpi_sum
#endif
    implicit none (type, external)
    real(real64) :: input(3,2), local(3,2), output(3,2), expected(3,2)
    real(real64) :: weights(max_orbitals)
    type(occupation_table) :: initial, final, excluded
    integer :: rank, ranks, bra_orbital, ket_orbital

    rank = 0
    ranks = 1
#ifdef TEST_MPI
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world, rank)
    call mpi_comm_size(mpi_comm_world, ranks)
#endif
    csf_count = 5
    orbital_count = 2
    orbital_kappa(:2) = -1
    kappa_by_group(1) = -1
    allocate(csf_subshell_occupations(2,5), csf_angular_codes(csf_total_j_slot,5))
    csf_subshell_occupations(2,:) = [2,1,0,1,2]
    csf_subshell_occupations(1,:) = 2 - csf_subshell_occupations(2,:)
    csf_angular_codes(csf_total_j_slot,:) = 1
    restrict_j_symmetries_flag = 1
    selected_initial_j_count = 1
    selected_initial_two_j_plus_one(1) = 1
    selected_final_j_count = 1
    selected_final_two_j_plus_one(1) = 3
    input(:,1) = [1,2,3]
    input(:,2) = [-1,0,-3]
    transition_block_count = 2
    cumulative_csf_counts(:2) = [2,5]
    kappa_group_count = 1
    initial_core_counts_by_group(1) = 0
    final_core_counts_by_group(1) = 0
    initial_orbital_counts_by_group(1) = 2
    final_orbital_counts_by_group(1) = 2
    initial_orbitals_by_group(1,:2) = [2,1]
    final_orbitals_by_group(1,:2) = [1,2]
    call prepare_occupations(initial,1,rank,ranks)
    call prepare_occupations(excluded,2,rank,ranks)
    selected_final_two_j_plus_one(1) = 1
    call prepare_occupations(final,2,rank,ranks)
    ! A scalar cannot transfer from 1s^2 (J=0) to the J=1 coupling of 1s 2s.
    csf_angular_codes(csf_total_j_slot,4) = 3
    call calculate_one_electron_scalar_coefficients(4,3,bra_orbital,ket_orbital,weights)
    if (bra_orbital /= 0) error stop "Forbidden scalar transfer between J blocks"
    deallocate(csf_subshell_occupations,csf_angular_codes)
    call check(initial,2.0_real64,[1,2,4])
    call check(initial,0.0_real64,[1,0,0])
    call check(excluded,2.0_real64,[1,1,1])
    call check(final,2.0_real64,[4,2,1])
#ifdef TEST_MPI
    call mpi_finalize()
#endif
contains
    subroutine check(table,diagonal,factors)
        type(occupation_table), intent(in) :: table
        integer, intent(in) :: factors(3)
        real(real64), intent(in) :: diagonal
        integer :: row
        call apply_occupation_factor(input,local,table,2,1,1,diagonal)
        expected = input*spread(factors,2,2)
        do row = 1,3
            if (mod(row-1,ranks) == rank) then
                if (any(local(row,:) /= expected(row,:))) error stop "incorrect local occupation"
            else
                if (any(local(row,:) /= 0)) error stop "duplicate occupation contribution"
            end if
        end do
#ifdef TEST_MPI
        call mpi_allreduce(local,output,size(local),mpi_double_precision,mpi_sum,mpi_comm_world)
#else
        output = local
#endif
        if (any(output /= expected)) error stop "incorrect occupation factor"
    end subroutine
end program
