module davidson_callbacks
    implicit none (type, external)
    private
    public :: davidson_matrix_vector_operator, davidson_basis_check

    ! Stateful transports can dispatch the same operator without saved procedure
    ! pointers or compiler-generated executable stack trampolines.
    type, abstract, public :: davidson_context
        logical :: checks = .false.
        integer :: product_status = 0
    contains
        procedure(dispatch_product), deferred :: apply
        procedure(inspect_basis), deferred :: inspect
    end type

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

        subroutine dispatch_product(self, multiply, purpose, n, width, vectors, images)
            use, intrinsic :: iso_fortran_env, only: real64
            import davidson_context, davidson_matrix_vector_operator
            implicit none (type, external)
            class(davidson_context), intent(inout) :: self
            procedure(davidson_matrix_vector_operator) :: multiply
            integer, intent(in) :: purpose, n, width
            real(real64), intent(in) :: vectors(n,width)
            real(real64), intent(inout) :: images(n,width)
        end subroutine

        subroutine inspect_basis(self, multiply, stage, iteration, n, columns, first, high_end, basis, products)
            use, intrinsic :: iso_fortran_env, only: real64
            import davidson_context, davidson_matrix_vector_operator
            implicit none (type, external)
            class(davidson_context), intent(inout) :: self
            procedure(davidson_matrix_vector_operator) :: multiply
            character(*), intent(in) :: stage
            integer, intent(in) :: iteration, n, columns, first
            logical, intent(in) :: high_end
            real(real64), intent(in) :: basis(n,columns), products(n,columns)
        end subroutine
    end interface
end module davidson_callbacks
