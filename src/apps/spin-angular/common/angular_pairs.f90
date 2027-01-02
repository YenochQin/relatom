! A diagonal always owns a position. An off-diagonal pair owns one only
! after the first retained contribution, even when T and several V terms survive.
module angular_pairs
    use ci_cache_io, only: order_event, writing_order
    use iso_fortran_env, only: int64, real64
    use angular_screening, only: require_finite
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use angular_pair_operations, only: emit_term, reserve_position
    use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
    use mcp_generation_options, only: angular_coefficient_cutoff
    implicit none (type, external)
    private
    public :: emit_scalar, emit_coulomb
contains
    subroutine emit_scalar(tiles,structure,column,row,position,counts,a,b,value)
        type(window_builder), intent(inout) :: tiles
        type(sparse_columns), intent(inout) :: structure
        integer, intent(in) :: column,row,a,b
        integer, intent(inout) :: position
        integer(int64), intent(inout) :: counts(31:)
        real(real64), intent(in) :: value

        call require_finite(value, "Angular T output", tiles%block,column,row)
        if (a /= b .and. abs(value) > angular_coefficient_cutoff) then
            call reserve_position(structure,tiles%block,column,row,position)
            call emit_term(tiles,structure,column,row,position,counts,31,a,b,0,0,value)
        end if
    end subroutine

    subroutine emit_coulomb(tiles,structure,column,row,position,counts,previous)
        type(window_builder), intent(inout) :: tiles
        type(sparse_columns), intent(inout) :: structure
        integer, intent(in) :: column,row,previous
        integer, intent(inout) :: position
        integer(int64), intent(inout) :: counts(31:)
        integer :: i,a,b,c,d,k
        real(real64) :: value

        do i = 1, angular_coefficient_count
            value = angular_coefficients(i)
            call require_finite(value, "Angular V output", tiles%block,column,row)
            if (.not. (abs(value) > angular_coefficient_cutoff)) cycle
            a = angular_coefficient_labels(1,i)
            b = angular_coefficient_labels(2,i)
            c = angular_coefficient_labels(3,i)
            d = angular_coefficient_labels(4,i)
            k = angular_coefficient_labels(5,i)
            if (writing_order) call order_event(tiles%block,column,row,angular_coefficient_labels(1:5,i),value)
            ! MCDHF assembles direct monopoles independently.
            if (k == 0 .and. a == c .and. b == d) cycle
            if (position == previous) call reserve_position(structure,tiles%block,column,row,position)
            call emit_term(tiles,structure,column,row,position,counts,32+k,a,b,c,d,value)
        end do
    end subroutine
end module angular_pairs
