module isotope_sequence
    use isotope_matrix_elements, only: isotope_terms, local_one_body, local_sms
    use isotope_fixed_groups, only: merge_groups
    use isotope_mpi_contractions, only: distribution, prepare_rows, distributed_one_body, distributed_sms
    use isotope_group_collectives, only: start_mpi_groups, gather_groups
    use mpi_state, only: mpi_rank, mpi_barrier, mpi_comm_world, mpi_error_code
    use selected_level_indices, only: active_level_count
    use isotope_fixed_groups, only: isotope_timer
    implicit none (type, external)
    private
    public :: contract
contains
    subroutine contract(terms,root_only,mixing_level_ends)
        type(isotope_terms), intent(in) :: terms
        logical, intent(in) :: root_only
        integer, intent(in) :: mixing_level_ends(:)
        type(distribution) :: work
        type(isotope_timer) :: timer

        call timer%start(mpi_rank,terms%one_hit,terms%sms_hit,root_only)
        call start_mpi_groups(active_level_count,terms%points,root_only)
        call timer%mark("groups")
        if (root_only) then
            call mpi_barrier(mpi_comm_world,mpi_error_code)
            if (mpi_rank==0) then
                call local_one_body(terms,.true.)
                call timer%mark("one_body")
                call local_sms(terms,.true.)
                call timer%mark("sms")
                call merge_groups()
                call timer%mark("merge")
            end if
            call mpi_barrier(mpi_comm_world,mpi_error_code)
        else
            call prepare_rows(terms,work,mixing_level_ends)
            call timer%mark("index")
            call distributed_one_body(terms,work)
            call timer%mark("one_body")
            call distributed_sms(terms,work)
            call timer%mark("sms")
            call work%rows%release()
            call timer%mark("release")
            call gather_groups()
            call timer%mark("gather_merge")
        end if
    end subroutine
end module isotope_sequence
