! Solve for initial radial orbitals in the Thomas–Fermi potential.
module estimate_thomas_fermi_orbitals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_thomas_fermi_orbitals
contains

    subroutine estimate_thomas_fermi_orbitals(matched_orbital_indices, matched_subshell_count)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use initial_orbital_selection, only: orbital_initialized
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: max_orbitals, current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description

        ! Procedure interfaces
        use solve_homogeneous_radial_equation_interface, only: solve_homogeneous_radial_equation
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: matched_subshell_count
        integer , intent(in) :: matched_orbital_indices(max_orbitals)

        ! Local declarations
        integer :: matched_subshell_index, orbital_index
        logical :: solve_failed

        do matched_subshell_index = 1, matched_subshell_count
            orbital_index = matched_orbital_indices(matched_subshell_index)
            if (orbital_initialized(orbital_index)) cycle
            ! Seed the leading coefficient of the radial expansion at the origin.
            current_radial_orbitals%origin_parameters(orbital_index) = 10.0_real64
            call solve_homogeneous_radial_equation (orbital_index, solve_failed)
            ! A failed estimate stays uninitialized so the user can select it again.
            if (solve_failed) then
                write (error_unit, "(A,I0,A)") "Cannot estimate the Thomas-Fermi radial wavefunction for ", &
                    orbital_principal_n(orbital_index), trim(orbital_symmetry_labels(orbital_index))
            else
                orbital_initialized(orbital_index) = .true.
                orbital_source_description(orbital_index) = "Thomas-Fermi"
            end if
        end do
    end subroutine estimate_thomas_fermi_orbitals
end module estimate_thomas_fermi_orbitals_interface
