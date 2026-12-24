! Merge local one-electron partners in rank order before constructing the origin source.
module mpi_origin_partners
    use iso_fortran_env, only: real64
    use mpi_element_counts, only: mpi_gather_displacements
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: mpi_allgather, mpi_allgatherv, mpi_comm_world, mpi_double_precision, &
        mpi_integer, mpi_process_count, mpi_success
    use scf_iteration_state, only: reserve_potential_coefficients, direct_coefficient_count, &
        direct_coefficient_capacity, direct_coefficients, direct_orbital_indices
    implicit none (type, external)
    private
    public :: gather_origin_partners
contains
    subroutine gather_origin_partners(orbital_index,recording)
        integer, intent(in) :: orbital_index
        logical, intent(in) :: recording
        integer :: counts(mpi_process_count), offsets(mpi_process_count)
        integer, allocatable :: indices(:)
        real(real64), allocatable :: coefficients(:)
        integer :: ierr,total,i,k,n

        if (mpi_process_count==1) return
        call mpi_allgather(direct_coefficient_count,1,mpi_integer,counts,1,mpi_integer,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        call mpi_gather_displacements(counts,offsets,total)
        if (total==0) return
        allocate(indices(total),coefficients(total),stat=ierr)
        if (ierr/=0) call abort_input_mpi()
        ! Even a rank with no local partners must pass a valid send buffer.
        call reserve_potential_coefficients(direct_orbital_indices,direct_coefficients,direct_coefficient_capacity,1)
        call mpi_allgatherv(direct_orbital_indices,direct_coefficient_count,mpi_integer,indices,counts,offsets, &
            mpi_integer,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        call mpi_allgatherv(direct_coefficients,direct_coefficient_count,mpi_double_precision,coefficients, &
            counts,offsets,mpi_double_precision,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()

        n = 0
        do i=1,total
            k = findloc(direct_orbital_indices(:n),indices(i),dim=1)
            if (k==0) then
                n = n+1
                if (n>direct_coefficient_capacity) call reserve_potential_coefficients( &
                    direct_orbital_indices,direct_coefficients,direct_coefficient_capacity,n)
                direct_orbital_indices(n) = indices(i)
                direct_coefficients(n) = coefficients(i)
            else
                direct_coefficients(k) = direct_coefficients(k)+coefficients(i)
            end if
        end do
        direct_coefficient_count = n
        if (recording) write(*,'(3(a,i0),a,*(1x,i0))') "SCF direct index=",orbital_index, &
            " unique=",n," effective=",direct_coefficient_count," rank_counts=",counts
    end subroutine
end module mpi_origin_partners
