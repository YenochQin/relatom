module biorthogonal_subshell_layout
    ! Module dependencies
    use grasp_parameters,   only: max_orbitals
    implicit none (type, external)

    ! Module constants
    integer, parameter :: max_biorthogonal_kappa_groups = 20

    ! Module state
    ! Group membership maps each orbital to its kappa group.
    ! Each group stores its ordered orbitals and the inverse position map.
    integer :: initial_kappa_group_by_orbital(max_orbitals)
    integer :: initial_orbital_counts_by_group(max_biorthogonal_kappa_groups)
    integer :: initial_orbitals_by_group(max_biorthogonal_kappa_groups, max_biorthogonal_kappa_groups)
    integer :: final_kappa_group_by_orbital(max_orbitals)
    integer :: final_orbital_counts_by_group(max_biorthogonal_kappa_groups)
    integer :: final_orbitals_by_group(max_biorthogonal_kappa_groups, max_biorthogonal_kappa_groups)
    integer :: initial_orbital_positions_by_group(max_biorthogonal_kappa_groups, max_orbitals), &
        final_orbital_positions_by_group(max_biorthogonal_kappa_groups, max_orbitals)
    ! Record each group’s kappa and the core-orbital counts in both bases.
    integer :: initial_core_counts_by_group(max_biorthogonal_kappa_groups), &
        final_core_counts_by_group(max_biorthogonal_kappa_groups), kappa_by_group(max_biorthogonal_kappa_groups)
    integer :: kappa_group_count
    integer :: biorthogonal_angular_unit
contains

    ! Origin coefficients transform linearly within a kappa group. Each resulting
    ! column needs the entire support of every orbital contributing to it.
    subroutine rotate_orbital_metadata(origins, last_points, rotation)
        use, intrinsic :: iso_fortran_env, only: real64
        real(real64), intent(inout) :: origins(:)
        integer, intent(inout) :: last_points(:)
        real(real64), intent(in) :: rotation(size(origins),size(origins))
        integer :: original_last(size(last_points)), column

        origins = matmul(origins, rotation)
        original_last = last_points
        do column = 1, size(last_points)
            last_points(column) = maxval(original_last, mask=abs(rotation(:,column)) > 0.0_real64)
        end do
    end subroutine rotate_orbital_metadata

    subroutine set_unpaired_rotations(block_orbital_count, orbital_rotation, ci_rotation)
        use, intrinsic :: iso_fortran_env, only: real64
        integer, intent(in) :: block_orbital_count
        real(real64), intent(out) :: orbital_rotation(block_orbital_count, block_orbital_count), &
            ci_rotation(block_orbital_count, block_orbital_count)
        integer :: diagonal_index

        orbital_rotation = 0.0_real64
        do diagonal_index = 1, block_orbital_count
            orbital_rotation(diagonal_index,diagonal_index) = 1.0_real64
        end do
        ci_rotation = orbital_rotation
    end subroutine set_unpaired_rotations
end module biorthogonal_subshell_layout
