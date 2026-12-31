module isotope_gather
    use iso_fortran_env, only: real64
    use mpi_f08
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_io_errors, only: fail_input_io_mpi
    use isotope_fixed_groups, only: groups_on_rank, group_offset, group_values, merge_groups
    implicit none (type, external)
    private
    public :: gather_groups
contains
    subroutine gather_groups()
        integer :: counts(0:mpi_process_count-1), offsets(0:mpi_process_count-1)
        integer :: rank, elements, status
        real(real64) :: unused(1)

        elements = size(group_values,1)*size(group_values,2)
        do rank = 0,mpi_process_count-1
            counts(rank) = elements*groups_on_rank(rank,mpi_process_count)
            offsets(rank) = elements*group_offset(rank,mpi_process_count)
        end do
        if (mpi_rank == 0) then
            call mpi_gatherv(mpi_in_place,0,mpi_double_precision,group_values,counts,offsets, &
                mpi_double_precision,0,mpi_comm_world,status)
        else
            call mpi_gatherv(group_values,counts(mpi_rank),mpi_double_precision,unused,counts,offsets, &
                mpi_double_precision,0,mpi_comm_world,status)
        end if
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Cannot gather isotope groups")
        if (mpi_rank == 0) call merge_groups()
    end subroutine
end module isotope_gather
