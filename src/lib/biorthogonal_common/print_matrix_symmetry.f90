module print_matrix_symmetry_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: print_matrix_symmetry
contains

    ! Print the row-packed lower triangle, including its diagonal.
    subroutine print_matrix_symmetry(packed_matrix, matrix_order)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: matrix_order
        real(real64), intent(in) :: packed_matrix(*)

        ! Local declarations
        integer :: packed_row_start, packed_row_end, matrix_row_index, packed_entry_index
        packed_row_start = 1
        packed_row_end = 0
        do matrix_row_index = 1, matrix_order
            packed_row_start = packed_row_start + matrix_row_index - 1
            packed_row_end = packed_row_end + matrix_row_index
            write (output_unit, '("0",2x,i3,4(1x,es14.6e3),/,(" ",5x,4(1x,es14.6e3)))') matrix_row_index, &
                (packed_matrix(packed_entry_index),packed_entry_index=packed_row_start,packed_row_end)
        end do
        return
        return
    end subroutine print_matrix_symmetry
end module print_matrix_symmetry_interface
