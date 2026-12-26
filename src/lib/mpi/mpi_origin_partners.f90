! Merge local one-electron partners in rank order before constructing the origin source.
module mpi_origin_partners
    use iso_fortran_env, only: real64
    use mpi_element_counts, only: mpi_gather_displacements
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: mpi_allgather, mpi_allgatherv, mpi_comm_world, mpi_double_precision, &
        mpi_integer, mpi_process_count, mpi_success
    use potential_coefficient_storage, only: reserve_potential_coefficients
    implicit none (type, external)
    private
    public :: gather_origin_partners
contains
    subroutine gather_origin_partners(orbital_index, recording, labels, values, count, capacity)
        integer, allocatable, intent(inout) :: labels(:)
        real(real64), allocatable, intent(inout) :: values(:)
        integer, intent(inout) :: count, capacity
        integer, intent(in) :: orbital_index
        logical, intent(in) :: recording
        integer :: counts(mpi_process_count), offsets(mpi_process_count)
        integer, allocatable :: indices(:)
        real(real64), allocatable :: coefficients(:)
        integer :: ierr,total,i,k,n

        if (mpi_process_count==1) return
        call mpi_allgather(count,1,mpi_integer,counts,1,mpi_integer,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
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
        if (recording) write(*,'(3(a,i0),a,*(1x,i0))') "SCF direct index=",orbital_index, &
            " unique=",n," effective=",count," rank_counts=",counts
    end subroutine
end module mpi_origin_partners
