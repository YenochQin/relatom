module combine_upper_lower_factors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: combine_upper_lower_factors
contains

    ! Compute A = U*L with full triangular output matrices and a unit diagonal in U.
    ! The workspace holds the reversed matrix and two packed triangles, using order**2 + order*(order+1) entries.
    subroutine combine_upper_lower_factors(input_matrix, upper_factor, lower_factor, matrix_order, workspace)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64

        ! Procedure interfaces
        use factor_lower_upper_interface, only: factor_lower_upper
        use write_matrix_interface, only: write_matrix
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: matrix_order
        real(real64), intent(in) :: input_matrix(matrix_order,matrix_order)
        real(real64), intent(out) :: upper_factor(matrix_order,matrix_order)
        real(real64), intent(out) :: lower_factor(matrix_order,matrix_order)
        real(real64), intent(inout) :: workspace(*)

        ! Local declarations
        integer :: next_workspace_index, reversed_matrix_start, row_index, packed_lower_start, packed_upper_start, outer_index, &
            inner_index, trace_level
        ! Reverse both indices with the permutation P(i,j) = delta(i,order+1-j).
        ! If P*A*P = Lp*Up, then A = (P*Lp*P)*(P*Up*P).
        next_workspace_index = 1
        reversed_matrix_start = next_workspace_index
        next_workspace_index = next_workspace_index + matrix_order**2
        do row_index = 1, matrix_order
            workspace(reversed_matrix_start-1+row_index:matrix_order*(matrix_order-1)+reversed_matrix_start-1+ &
                & row_index:matrix_order) = input_matrix(matrix_order+1-row_index,matrix_order:1:(-1))
        end do
        ! Factor the reversed matrix into packed lower and upper triangles.
        packed_lower_start = next_workspace_index
        next_workspace_index = next_workspace_index + matrix_order*(matrix_order + 1)/2
        packed_upper_start = next_workspace_index
        next_workspace_index = next_workspace_index + matrix_order*(matrix_order + 1)/2
        call factor_lower_upper (workspace(reversed_matrix_start), workspace(packed_lower_start), workspace(packed_upper_start), &
                & matrix_order)
        ! Reverse and unpack both factors. P*Lp*P is upper triangular and P*Up*P is lower triangular.
        upper_factor = 0.0_real64
        lower_factor = 0.0_real64
        do outer_index = 1, matrix_order
            do inner_index = 1, outer_index
                upper_factor(inner_index,outer_index) = workspace(packed_lower_start-1+(matrix_order+1-inner_index)* &
                & (matrix_order+1-inner_index-1)/2+(matrix_order+1-&
                    outer_index))
                lower_factor(outer_index,inner_index) = workspace(packed_upper_start-1+(matrix_order+1-inner_index)* &
                & (matrix_order+1-inner_index-1)/2+(matrix_order+1-&
                    outer_index))
            end do
        end do
        trace_level = 0
        if (trace_level /= 0) then
            write (output_unit, *) " U and L from combine_upper_lower_factors "
            call write_matrix (upper_factor, matrix_order, matrix_order, matrix_order, matrix_order)
            call write_matrix (lower_factor, matrix_order, matrix_order, matrix_order, matrix_order)
        end if

        return
    end subroutine combine_upper_lower_factors
end module combine_upper_lower_factors_interface
