! Resolve EOL input sentinels in the same order for the selection summary and both solvers.
module eol_weights
    use iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: normalized_eol_weights
contains
    subroutine normalized_eol_weights(weights)
        use ieee_arithmetic, only: ieee_quiet_eq
        use scf_iteration_state, only: requested_level_weights
        use atomic_calculation_state, only: selected_level_count
        use level_symmetry_metadata, only: packed_block_symmetries
        use eol_level_blocks, only: level_block_indices
        real(real64), intent(out) :: weights(:)
        real(real64) :: total
        integer :: i

        total = 0.0_real64
        do i = 1, selected_level_count
            if (ieee_quiet_eq(requested_level_weights(i), -2.0_real64)) then
                weights(i) = 1.0_real64
            else if (ieee_quiet_eq(requested_level_weights(i), -1.0_real64)) then
                weights(i) = abs(packed_block_symmetries(level_block_indices(i)))
            else
                weights(i) = requested_level_weights(i)
            end if
            total = total + weights(i)
        end do
        weights = weights / total
    end subroutine
end module eol_weights
