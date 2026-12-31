! Merge local one-electron partners in rank order before constructing the origin source.
module mpi_partner_merge
    use iso_fortran_env, only: real64
    use mpi_element_counts, only: mpi_gather_displacements
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: mpi_allgatherv, mpi_comm_world, mpi_double_precision, &
        mpi_integer, mpi_process_count, mpi_success
    use potential_coefficient_storage, only: reserve_potential_coefficients
    implicit none (type, external)
    private
    public :: merge_origin_partners
contains
    subroutine merge_origin_partners(labels,values,count,capacity,counts)
        integer, allocatable, intent(inout) :: labels(:)
        real(real64), allocatable, intent(inout) :: values(:)
        integer, intent(inout) :: count,capacity
        integer, intent(in) :: counts(mpi_process_count)
        integer :: offsets(mpi_process_count)
        integer, allocatable :: indices(:)
        real(real64), allocatable :: coefficients(:)
        integer :: ierr,total,i,k,n

        call mpi_gather_displacements(counts,offsets,total)
        if (total==0) return
        allocate(indices(total),coefficients(total),stat=ierr)
        if (ierr/=0) call abort_input_mpi()
        ! Even a rank with no local partners must pass a valid send buffer.
        call reserve_potential_coefficients(labels,values,capacity,1)
        call mpi_allgatherv(labels,count,mpi_integer,indices,counts,offsets, &
            mpi_integer,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        call mpi_allgatherv(values,count,mpi_double_precision,coefficients, &
            counts,offsets,mpi_double_precision,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()

        n = 0
        do i=1,total
            k = findloc(labels(:n),indices(i),dim=1)
            if (k==0) then
                n = n+1
                if (n > capacity) call reserve_potential_coefficients(labels, values, capacity, n)
                labels(n) = indices(i)
                values(n) = coefficients(i)
            else
                values(k) = values(k)+coefficients(i)
            end if
        end do
        count = n
    end subroutine
end module mpi_partner_merge
