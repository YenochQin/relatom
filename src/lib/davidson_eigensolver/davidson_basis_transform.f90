module davidson_basis_transform
    implicit none (type, external)

    ! Module interface
    private
    public :: transform_davidson_basis
contains
    subroutine transform_davidson_basis(row_count, input_column_count, output_column_count, transformation_coefficients, &
        transformed_row, vector_columns)
        ! Module dependencies
        ! Right-multiply the vector matrix by the coefficients, overwriting its leading columns.
        use, intrinsic :: iso_fortran_env, only: real64
        use blas_lapack_interfaces, only: dcopy, dgemv
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: row_count
        integer, intent(in) :: input_column_count
        integer, intent(in) :: output_column_count
        real(real64)  :: transformation_coefficients(input_column_count*output_column_count)
        real(real64)  :: transformed_row(output_column_count)
        real(real64)  :: vector_columns(row_count*input_column_count)

        ! Local declarations
        integer :: row_index
        ! Compute the entire row before overwriting it. Successive columns are row_count elements apart.
        do row_index = 1, row_count
            call dgemv ("T", input_column_count, output_column_count, 1.0_real64, transformation_coefficients, &
                input_column_count, vector_columns(row_index), row_count, 0.0_real64, transformed_row, 1)
            call dcopy (output_column_count, transformed_row, 1, vector_columns(row_index), row_count)
        end do

        return
    end subroutine transform_davidson_basis
end module davidson_basis_transform
