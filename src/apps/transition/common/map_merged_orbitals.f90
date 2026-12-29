! Map the merged (n, kappa) order to each state's radial orbital indices.
module map_merged_orbitals_interface
    use grasp_parameters, only: max_orbitals
    implicit none (type, external)

    ! Module interface
    private
    public :: map_merged_orbitals, valid_transition_orbitals
    integer, public, protected :: merged_to_final_orbital_index(max_orbitals), merged_to_initial_orbital_index(max_orbitals)
contains

    subroutine map_merged_orbitals
        ! Module dependencies
        use biorthogonal_orbital_sets, only: final_orbital_count, initial_orbital_count, final_orbital_principal_n, &
            final_orbital_kappa, initial_orbital_principal_n, initial_orbital_kappa
        use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n
        implicit none (type, external)

        ! Local declarations
        integer :: final_orbital_index
        integer :: orbital_index, initial_orbital_index
        ! Zero denotes an orbital absent from that state.
        merged_to_initial_orbital_index(:orbital_count) = 0
        merged_to_final_orbital_index(:orbital_count) = 0
        do orbital_index = 1, orbital_count
            do initial_orbital_index = 1, initial_orbital_count
                if (orbital_principal_n(orbital_index)/=initial_orbital_principal_n(initial_orbital_index) .or. &
                    orbital_kappa(orbital_index)/=initial_orbital_kappa(initial_orbital_index)) cycle
                merged_to_initial_orbital_index(orbital_index) = initial_orbital_index
            end do
            do final_orbital_index = 1, final_orbital_count
                if (orbital_principal_n(orbital_index)/=final_orbital_principal_n(final_orbital_index) .or. &
                    orbital_kappa(orbital_index)/=final_orbital_kappa(final_orbital_index)) cycle
                merged_to_final_orbital_index(orbital_index) = final_orbital_index
            end do
        end do

        return
    end subroutine map_merged_orbitals

    ! The two packed indices belong to the merged basis. Only the indicated side
    ! must contain each orbital. The radial integral uses their common support.
    logical function valid_transition_orbitals(bra, ket) result(valid)
        use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count
        use orbital_csf_basis, only: orbital_count
        use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals
        use radial_grid_state, only: radial_point_count
        use grasp_parameters, only: max_radial_points
        integer, intent(in) :: bra, ket
        integer :: left, right, last

        valid = .false.
        if (min(bra,ket) < 1 .or. max(bra,ket) > orbital_count) return
        left = merged_to_initial_orbital_index(bra)
        right = merged_to_final_orbital_index(ket)
        if (left < 1 .or. left > initial_orbital_count .or. right < 1 .or. right > final_orbital_count) return
        last = min(initial_radial_orbitals%last_grid_index(left), final_radial_orbitals%last_grid_index(right))
        valid = last >= 1 .and. last <= min(radial_point_count,max_radial_points)
    end function valid_transition_orbitals
end module map_merged_orbitals_interface
