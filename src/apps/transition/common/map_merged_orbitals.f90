! Map the merged (n, kappa) order to each state's radial orbital indices.
module map_merged_orbitals_interface
    use grasp_parameters, only: max_orbitals
    implicit none (type, external)

    ! Module interface
    private
    public :: map_merged_orbitals
    integer, public, protected :: merged_to_final_orbital_index(max_orbitals), merged_to_initial_orbital_index(max_orbitals)
contains

    subroutine map_merged_orbitals
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use biorthogonal_orbital_sets, only: final_orbital_count, initial_orbital_count, final_orbital_principal_n, &
            final_orbital_kappa, initial_orbital_principal_n, initial_orbital_kappa
        use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n
        implicit none (type, external)

        ! Local declarations
        integer :: final_orbital_index
        integer :: orbital_index, initial_orbital_index
        ! Zero denotes an orbital absent from that state.
        merged_to_initial_orbital_index(:orbital_count) = 0.0_real64
        merged_to_final_orbital_index(:orbital_count) = 0.0_real64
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
end module map_merged_orbitals_interface
