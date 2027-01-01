module jj2lsj_unique_labels
    ! Module dependencies
    use jj2lsj_label_blocks, only: label_level, read_header, read_label_block, assign_block, write_label_block
    use iso_fortran_env, only: real64
    use jj2lsj_profile, only: profile_emit,profile_time
    implicit none (type, external)

    ! Module interface
    private
    public :: assign_unique_lsj_labels
contains
    subroutine assign_unique_lsj_labels(lsj_label_unit, unique_summary_unit, unique_label_unit)
        ! Arguments
        integer, intent(in) :: lsj_label_unit, unique_summary_unit, unique_label_unit

        ! Local declarations
        type(label_level), allocatable :: levels(:)
        integer :: count, longest
        logical :: last_block
        real(real64) :: phase_start

        call read_header(lsj_label_unit,unique_label_unit)
        do
            phase_start = profile_time()
            call read_label_block(lsj_label_unit,levels,count,longest,last_block)
            call profile_emit("unique_read",phase_start,items=count)
            phase_start = profile_time()
            call assign_block(lsj_label_unit,unique_summary_unit,levels(:count),longest)
            call profile_emit("unique_assign_summary",phase_start,items=count)
            phase_start = profile_time()
            call write_label_block(unique_label_unit,levels(:count))
            if (.not.last_block) write(unique_label_unit,"(A)") " "
            call profile_emit("unique_write",phase_start,items=count)
            deallocate(levels)
            if (last_block) exit
        end do
    end subroutine assign_unique_lsj_labels
end module jj2lsj_unique_labels
