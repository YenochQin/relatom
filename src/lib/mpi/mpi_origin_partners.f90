module mpi_origin_partners
    use iso_fortran_env, only: real64
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: mpi_allgather,mpi_comm_world,mpi_integer,mpi_process_count,mpi_success
    use mpi_partner_merge, only: merge_origin_partners
    implicit none (type, external)
    private
    public :: gather_origin_partners
contains
    subroutine gather_origin_partners(labels, values, count, capacity)
        integer, allocatable, intent(inout) :: labels(:)
        real(real64), allocatable, intent(inout) :: values(:)
        integer, intent(inout) :: count, capacity
        integer :: counts(mpi_process_count),ierr
        if (mpi_process_count==1) return
        call mpi_allgather(count,1,mpi_integer,counts,1,mpi_integer,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        call merge_origin_partners(labels,values,count,capacity,counts)
    end subroutine
end module mpi_origin_partners
