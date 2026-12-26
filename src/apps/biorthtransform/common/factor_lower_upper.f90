module factor_lower_upper_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: factor_lower_upper
contains

    ! Compute A = L*U without pivoting. L has a unit diagonal. Both packed triangles include the diagonal.
    ! For one-based indices, pack L(i,j) by row at i*(i-1)/2+j and U(i,j) by column at j*(j-1)/2+i.
    ! At each pivot, form the rest of the row of U before dividing by its diagonal to obtain the column of L.
    subroutine factor_lower_upper(input_matrix, packed_lower_factor, packed_upper_factor, matrix_order)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64

        ! Procedure interfaces
        use print_matrix_symmetry_interface, only: print_matrix_symmetry
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: matrix_order
        real(real64), intent(in) :: input_matrix(matrix_order,matrix_order)
        real(real64), intent(out) :: packed_lower_factor(*)
        real(real64), intent(inout) :: packed_upper_factor(*)

        ! Local declarations
        integer :: pivot_index, column_index, row_index, trace_level
        integer :: pivot_offset, column_offset, row_offset
        real(real64) :: inverse_upper_pivot

        do pivot_index = 1, matrix_order
            pivot_offset = pivot_index*(pivot_index-1)/2
            do column_index = pivot_index, matrix_order
                column_offset = column_index*(column_index-1)/2
                packed_upper_factor(column_offset+pivot_index) = input_matrix(pivot_index,column_index) - &
                    dot_product(packed_lower_factor(pivot_offset+1:pivot_offset+pivot_index-1), &
                                packed_upper_factor(column_offset+1:column_offset+pivot_index-1))
            end do
            inverse_upper_pivot = 1.0_real64/packed_upper_factor(pivot_offset+pivot_index)
            packed_lower_factor(pivot_offset+pivot_index) = 1.0_real64
            do row_index = pivot_index + 1, matrix_order
                row_offset = row_index*(row_index-1)/2
                packed_lower_factor(row_offset+pivot_index) = (input_matrix(row_index,pivot_index) - &
                    dot_product(packed_lower_factor(row_offset+1:row_offset+pivot_index-1), &
                                packed_upper_factor(pivot_offset+1:pivot_offset+pivot_index-1)))*inverse_upper_pivot
            end do
        end do
        trace_level = 0
        if (trace_level /= 0) then
            write (output_unit, *) " L MATRIX "
            call print_matrix_symmetry (packed_lower_factor, matrix_order)
            write (output_unit, *) " U MATRIX ( TRANSPOSED ) "
            call print_matrix_symmetry (packed_upper_factor, matrix_order)
        end if
        return
    end subroutine factor_lower_upper
end module factor_lower_upper_interface
