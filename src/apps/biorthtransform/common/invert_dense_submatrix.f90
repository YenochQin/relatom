module invert_dense_submatrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: invert_dense_submatrix
contains

    ! Invert the leading submatrix in place, using a workspace of the same leading dimension.
    ! Handle a scalar directly and report a singular matrix through fail_input_io.
    subroutine invert_dense_submatrix(matrix, inverse_workspace, leading_dimension, submatrix_order, abort_handler)
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use, intrinsic :: iso_fortran_env, only: real64

        use input_error_handling, only: abort_input, fail_input_io
        use invert_banded_matrix_interface, only: invert_banded_matrix
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: leading_dimension
        integer, intent(in) :: submatrix_order
        real(real64), intent(inout) :: matrix(leading_dimension,leading_dimension)
        real(real64)  :: inverse_workspace(leading_dimension,leading_dimension)
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        integer      :: inversion_status
        real(real64) :: determinant, singularity_tolerance

        inversion_status = 0
        if (submatrix_order == 1) then
            if (matrix(1,1) /= 0.0_real64) then
                matrix(1,1) = 1.0_real64/matrix(1,1)
            else
                inversion_status = 1
            end if
        else
            determinant = 0.0_real64
            singularity_tolerance = 0.0_real64
            call invert_banded_matrix (matrix, inverse_workspace, submatrix_order, determinant, singularity_tolerance, &
                & inversion_status, leading_dimension)
        end if
        if (inversion_status /= 0) then
            write (error_unit, "(A,I3)") "Matrix inversion failed with inversion_status = ", inversion_status
            call fail_input_io(0, -1, "Singular biorthogonal overlap matrix", abort_handler)
        end if
        return
    end subroutine invert_dense_submatrix
end module invert_dense_submatrix_interface
