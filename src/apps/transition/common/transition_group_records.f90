module transition_group_records
    use iso_fortran_env, only: real64, int64
    use binary_stream_writer, only: stream_writer
    use transition_multipoles, only: multipole, max_requests
    use transition_basis_blocks, only: transition_block, multipole_run
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: append_group, block_work, check_generation
    type :: block_work
        integer(int64) :: visited = 0, prepared = 0, sort_ticks(max_requests) = 0
    end type
contains
    ! Each selected tensor is evaluated once per accepted pair. A diagonal
    ! evaluation may emit a term for every orbital, or no terms at all.
    subroutine check_generation(work,rank,ranks,bra,ket,selected,ops,runs)
        use input_error_handling, only: fail_file_io
        use orbital_csf_basis, only: orbital_count
        type(block_work), intent(in) :: work
        integer, intent(in) :: rank,ranks,selected(:)
        type(transition_block), intent(in) :: bra,ket
        type(multipole), intent(in) :: ops(:)
        type(multipole_run), intent(in) :: runs(:)
        integer(int64) :: rows
        integer :: j,k

        rows = (int(bra%csfs,int64)+ranks-1-max(0,rank))/ranks
        if (work%visited /= rows*ket%csfs .or. work%prepared > work%visited) &
            call fail_file_io("Transition generation",1,"Inconsistent block traversal")
        do j = 1,size(selected)
            k = selected(j)
            if (runs(k)%angular(bra%index,ket%index)%terms > min(int(huge(0),int64),work%prepared)*orbital_count) &
                call fail_file_io("Transition "//ops(k)%name,1,"More terms than prepared orbital pairs")
        end do
    end subroutine check_generation

    subroutine append_group(output,a,b,bra,ket,weights)
        type(stream_writer), intent(inout) :: output
        integer, intent(in) :: a,b,bra(:),ket(:)
        real(real64), intent(in) :: weights(:)
        integer :: position

        call output%append([a*orbital_index_radix+b,size(weights)])
        do position=1,size(weights)
            call output%append(bra(position))
            call output%append(ket(position))
            call output%append(weights(position))
        end do
    end subroutine
end module transition_group_records
