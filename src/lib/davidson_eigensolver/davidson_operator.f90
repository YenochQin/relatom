module davidson_operator
    implicit none (type, external)
    private
    public :: davidson_matrix_vector_operator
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
    end interface
end module davidson_operator
