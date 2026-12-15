module davidson_callbacks
    implicit none (type, external)
    private
    public :: davidson_matrix_vector_operator, davidson_basis_check

    ! Procedure interfaces
    ! Read vector_count input columns and overwrite their products with the original matrix A.
    abstract interface
        subroutine davidson_matrix_vector_operator(matrix_order, vector_count, input_vectors, output_vectors)
            ! Module dependencies
            use, intrinsic :: iso_fortran_env, only: real64
            implicit none (type, external)

            ! Arguments
            integer, intent(in) :: matrix_order, vector_count
            real(real64), intent(in) :: input_vectors(matrix_order,vector_count)
            real(real64), intent(inout) :: output_vectors(matrix_order,vector_count)
        end subroutine davidson_matrix_vector_operator

        ! Each check observes the current columns without modifying the solver work arrays.
        subroutine davidson_basis_check(multiply, stage, iteration, matrix_order, column_count, first_column, &
            high_end, basis, products)
            use, intrinsic :: iso_fortran_env, only: real64
            import davidson_matrix_vector_operator
            implicit none (type, external)
            procedure(davidson_matrix_vector_operator) :: multiply
            character(*), intent(in) :: stage
            integer, intent(in) :: iteration, matrix_order, column_count, first_column
            logical, intent(in) :: high_end
            real(real64), intent(in) :: basis(matrix_order,column_count), products(matrix_order,column_count)
        end subroutine davidson_basis_check
    end interface
end module davidson_callbacks
