module jj2lsj_unique_labels
    ! Module dependencies
    use jj2lsj_label_blocks, only: label_level, read_header, read_label_block, assign_block, write_label_block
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

        call read_header(lsj_label_unit,unique_label_unit)
        do
            call read_label_block(lsj_label_unit,levels,count,longest,last_block)
            call assign_block(lsj_label_unit,unique_summary_unit,levels(:count),longest)
            call write_label_block(unique_label_unit,levels(:count))
            if (.not.last_block) write(unique_label_unit,"(A)") " "
            deallocate(levels)
            if (last_block) exit
        end do
    end subroutine assign_unique_lsj_labels
end module jj2lsj_unique_labels
