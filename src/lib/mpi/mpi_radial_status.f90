module mpi_radial_status
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_allreduce, mpi_min, mpi_integer, mpi_character, &
        mpi_bcast, mpi_comm_world, mpi_success
    use mpi_io_errors, only: abort_input_mpi
    use radial_status, only: radial_issue
    implicit none (type, external)
    private
    public :: agree_radial_issue, check_phase_codes
contains
    ! Compare both the sign and use of the near-zero rule. Never enter
    ! a collective from the projection loop, which can exit early on error.
    subroutine check_phase_codes(codes,issue)
        integer, intent(in) :: codes(:)
        type(radial_issue), intent(inout) :: issue
        integer :: bounds(size(codes),2),i,ierr
        if (mpi_process_count==1.or.issue%stage/="") return
        call mpi_allreduce([codes,-codes],bounds,size(bounds),mpi_integer,mpi_min,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        do i=1,size(codes)
            if (bounds(i,1)/=-bounds(i,2)) then
                issue = radial_issue("correlation_phase","inconsistent_sign",orbital=i,rank=-1)
                return
            end if
        end do
    end subroutine

    ! One reduction on success. Break simultaneous failures by lowest rank.
    subroutine agree_radial_issue(issue)
        type(radial_issue), intent(inout) :: issue
        integer :: local,owner,ierr,indices(2)

        if (mpi_process_count==1) return
        local = merge(mpi_rank,mpi_process_count,issue%stage/="")
        call mpi_allreduce(local,owner,1,mpi_integer,mpi_min,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        if (owner==mpi_process_count) return
        issue%rank = owner
        indices = [issue%orbital,issue%point]
        call mpi_bcast(indices,2,mpi_integer,owner,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        issue%orbital = indices(1)
        issue%point = indices(2)
        call mpi_bcast(issue%stage,len(issue%stage),mpi_character,owner,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
        call mpi_bcast(issue%reason,len(issue%reason),mpi_character,owner,mpi_comm_world,ierr)
        if (ierr/=mpi_success) call abort_input_mpi()
    end subroutine
end module mpi_radial_status
