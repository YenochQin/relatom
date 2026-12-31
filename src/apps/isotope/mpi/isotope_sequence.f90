module isotope_sequence
    use isotope_matrix_elements, only: isotope_terms, local_one_body, local_sms
    use isotope_fixed_groups, only: merge_groups
    use isotope_mpi_contractions, only: distribution, prepare_rows, distributed_one_body, distributed_sms
    use isotope_group_collectives, only: start_mpi_groups, gather_groups
    use mpi_state, only: mpi_rank, mpi_barrier, mpi_comm_world, mpi_error_code
    use selected_level_indices, only: active_level_count
    implicit none (type, external)
    private
    public :: contract
contains
    subroutine contract(terms,root_only,mixing_level_ends)
        type(isotope_terms), intent(in) :: terms
        logical, intent(in) :: root_only
        integer, intent(in) :: mixing_level_ends(:)
        type(distribution) :: work

        call start_mpi_groups(active_level_count,terms%points,root_only)
        if (root_only) then
            call mpi_barrier(mpi_comm_world,mpi_error_code)
            if (mpi_rank==0) then
                call local_one_body(terms,.true.)
                call local_sms(terms,.true.)
                call merge_groups()
            end if
            call mpi_barrier(mpi_comm_world,mpi_error_code)
        else
            call prepare_rows(terms,work,mixing_level_ends)
            call distributed_one_body(terms,work)
            call distributed_sms(terms,work)
            call work%rows%release()
            call gather_groups()
        end if
    end subroutine
end module isotope_sequence
