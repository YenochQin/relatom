module reduce_sparse_matrix_product_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: reduce_sparse_matrix_product
contains

    ! Accumulate both contributions from a local off-diagonal vector of the symmetric Hamiltonian.
    ! dl is the dot product for the current row. dc receives the contributions to the partner rows.
    subroutine reduce_sparse_matrix_product(partner_count, partner_input_values, partner_product_values, &
        off_diagonal_matrix_values, current_input_value, current_row_product)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: partner_count
        real(real64), intent(in) :: current_input_value
        real(real64), intent(out) :: current_row_product
        real(real64), intent(in) :: partner_input_values(*)
        real(real64), intent(inout) :: partner_product_values(*)
        real(real64), intent(in) :: off_diagonal_matrix_values(partner_count)

        ! Local declarations
        real(real64) :: off_diagonal_dot_product

        off_diagonal_dot_product = 0.0_real64
        off_diagonal_dot_product = dot_product(off_diagonal_matrix_values,partner_input_values(:partner_count))
        partner_product_values(:partner_count) = partner_product_values(:partner_count) + current_input_value* &
            off_diagonal_matrix_values
        current_row_product = off_diagonal_dot_product

        return
    end subroutine reduce_sparse_matrix_product
end module reduce_sparse_matrix_product_interface
