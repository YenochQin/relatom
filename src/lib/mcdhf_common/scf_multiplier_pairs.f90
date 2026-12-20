! Select the same orthogonality constraints for serial and MPI MCDHF.
module scf_multiplier_pairs
    use iso_fortran_env, only: real64, output_unit
    use grasp_parameters, only: max_orbitals, orbital_index_radix
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_two_j, orbital_principal_n, orbital_symmetry_labels
    use fixed_orbital_flags, only: is_orbital_fixed
    use orbital_lagrange_multipliers, only: lagrange_multiplier_count, lagrange_multiplier_values, lagrange_orbital_pair_labels
    use scf_iteration_state, only: first_multiplier_call, orbital_occupation_weights
    use scf_orbital_order, only: orbital_update_order
    use atomic_calculation_state, only: working_tolerance
    implicit none (type, external)
    private
    public :: initialize_multiplier_pairs
contains
    ! The CSF core describes occupations, not which radial columns may vary.
    ! Keep the original ordering and pack the earlier index in the low digit.
    subroutine initialize_multiplier_pairs(rank)
        integer, intent(in) :: rank
        integer :: earlier, later, first, second, pair, status
        integer :: labels(max_orbitals*(max_orbitals-1)/2)
        logical :: seen(max_orbitals), full(max_orbitals)
        real(real64) :: tolerance

        ! Replay restores the actual recorded list, including historical selections.
        if (.not.first_multiplier_call) return
        tolerance = 0.01_real64 * working_tolerance
        seen = .false.
        lagrange_multiplier_count = 0
        do later = 1, orbital_count
            second = orbital_update_order(later)
            if (second < 1 .or. second > orbital_count) error stop "Invalid SCF update index"
            if (seen(second)) error stop "Duplicate SCF update index"
            seen(second) = .true.
            full(second) = abs(orbital_occupation_weights(second) - real(orbital_two_j(second)+1,real64)) < tolerance
            do earlier = 1, later-1
                first = orbital_update_order(earlier)
                if (orbital_kappa(first) /= orbital_kappa(second)) cycle
                if (is_orbital_fixed(first) .and. is_orbital_fixed(second)) cycle
                if (.not.is_orbital_fixed(first) .and. .not.is_orbital_fixed(second) .and. full(first) .and. full(second)) cycle
                lagrange_multiplier_count = lagrange_multiplier_count + 1
                labels(lagrange_multiplier_count) = first + orbital_index_radix*second
            end do
        end do

        if (lagrange_multiplier_count > 0) then
            allocate(lagrange_orbital_pair_labels(lagrange_multiplier_count), &
                lagrange_multiplier_values(lagrange_multiplier_count), stat=status)
            if (status /= 0) error stop "Cannot allocate SCF multipliers"
            lagrange_orbital_pair_labels = labels(:lagrange_multiplier_count)
        end if
        first_multiplier_call = .false.
        if (rank /= 0) return
        if (lagrange_multiplier_count == 0) then
            write(output_unit,'(/,"Lagrange multipliers are not required")')
            return
        end if
        write(output_unit,'(/,"Include Lagrange multipliers between:"/)')
        do pair = 1, lagrange_multiplier_count
            first = mod(labels(pair),orbital_index_radix)
            second = labels(pair)/orbital_index_radix
            write(output_unit,'(13x,2(2x,1i2,1a2))') orbital_principal_n(first), orbital_symmetry_labels(first), &
                orbital_principal_n(second), orbital_symmetry_labels(second)
        end do
    end subroutine initialize_multiplier_pairs
end module scf_multiplier_pairs
