! Build the orbital transformation for a subshell symmetry group.
module build_subshell_transformation_matrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_subshell_transformation_matrix
contains

    ! Factor the orbital rotation as L*U. The CI transformation takes the strict lower triangle from
    ! I - L and the upper triangle, including the diagonal, from the inverse of U.
    subroutine build_subshell_transformation_matrix(orbital_rotation, ci_transformation, workspace, orbital_count, abort_handler)
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64

        use factor_lower_upper_interface, only: factor_lower_upper
        use input_error_handling, only: abort_input
        use invert_dense_submatrix_interface, only: invert_dense_submatrix
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_count
        real(real64)  :: orbital_rotation(orbital_count,orbital_count)
        real(real64), intent(out) :: ci_transformation(orbital_count,orbital_count)
        real(real64), intent(inout) :: workspace(*)
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        integer :: next_workspace_index, packed_lower_start, packed_upper_start, row_index, column_index
        ! Reserve orbital_count*(orbital_count+1)/2 entries for L and orbital_count**2 for U and scratch.
        next_workspace_index = 1
        packed_lower_start = next_workspace_index
        next_workspace_index = packed_lower_start + orbital_count*(orbital_count + 1)/2
        packed_upper_start = next_workspace_index
        next_workspace_index = packed_upper_start + orbital_count**2
        call factor_lower_upper (orbital_rotation, workspace(packed_lower_start), workspace(packed_upper_start), orbital_count)
        ! Unpack U before reusing its packed storage as inversion scratch.
        ci_transformation = 0.0_real64
        do row_index = 1, orbital_count
            do column_index = row_index, orbital_count
                ci_transformation(row_index,column_index) = workspace(packed_upper_start-1+column_index*(column_index-1)/2+ &
                & row_index)
            end do
        end do
        call invert_dense_submatrix (ci_transformation, workspace(packed_upper_start), orbital_count, orbital_count, abort_handler)
        ! Fill the strict lower triangle from -L, keeping the diagonal from the inverse of U.
        do row_index = 1, orbital_count
            ci_transformation(row_index,:row_index-1) = -workspace(packed_lower_start+row_index*(row_index-1)/2:row_index-2+ &
                & packed_lower_start+row_index*(row_index-1)/2)
        end do
        return
    end subroutine build_subshell_transformation_matrix
end module build_subshell_transformation_matrix_interface
