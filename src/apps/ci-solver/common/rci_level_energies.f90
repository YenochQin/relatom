! Report the energies and requested relative level spacings for a symmetry block.
module rci_level_energies
    implicit none (type, external)

    ! Module interface
    private
    public :: write_level_energies
contains

    ! Restore the common shift and convert Hartrees using the current wavenumber and eV factors.
    ! Mode 0 prints only absolute energies. Modes 1 and 2 add adjacent or lowest-level spacings, and mode 3 adds both.
    subroutine write_level_energies(hamiltonian_energy_shift, shifted_eigenvalues, block_two_j_plus_one, block_parity_sign, &
        level_indices, level_count, mode)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: hartree_to_ev, hartree_to_wavenumber_cm
        use angular_symmetry_labels, only: format_j_label, format_level_label, parity_labels
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: block_two_j_plus_one
        integer, intent(in) :: block_parity_sign
        integer, intent(in) :: level_count
        integer, intent(in) :: mode
        real(real64), intent(in) :: hamiltonian_energy_shift
        integer, intent(in) :: level_indices(level_count)
        real(real64), intent(in) :: shifted_eigenvalues(level_count)

        ! Local declarations
        integer      :: level_position, selected_level_index, parity_label_index
        real(real64) :: energy_hartree, ecm, eev
        ! Always print the eigenenergies
        write (summary_output_unit, '(/,"Eigenenergies:")')
        write (summary_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
        do level_position = 1, level_count
            selected_level_index = level_indices(level_position)
            energy_hartree = shifted_eigenvalues(level_position) + hamiltonian_energy_shift
            ecm = energy_hartree*hartree_to_wavenumber_cm
            eev = energy_hartree*hartree_to_ev
            parity_label_index = (block_parity_sign + 3)/2
            write (summary_output_unit, '(a4,1x,2a,3es23.14e3)') format_level_label(selected_level_index), &
                format_j_label(block_two_j_plus_one), &
                parity_labels(parity_label_index), energy_hartree, &
                & ecm, eev
        end do
        if (level_count > 1) then
            ! Energy separations
            if (mode==1 .or. mode==3) then
                write (summary_output_unit, '(/,"Energy of each level relative to immediately lower"," level:")')
                write (summary_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
                do level_position = 2, level_count
                    selected_level_index = level_indices(level_position)
                    energy_hartree = shifted_eigenvalues(level_position) - shifted_eigenvalues(level_position-1)
                    ecm = energy_hartree*hartree_to_wavenumber_cm
                    eev = energy_hartree*hartree_to_ev
                    parity_label_index = (block_parity_sign + 3)/2
                    write (summary_output_unit, '(a4,1x,2a,3es23.14e3)') format_level_label(selected_level_index), &
                        format_j_label(block_two_j_plus_one), parity_labels(parity_label_index), &
                        & energy_hartree, ecm, eev
                end do
            end if
            ! Energies relative to level 1
            if (mode==2 .or. mode==3) then
                write (summary_output_unit, '(/,"Energy of each level relative to lowest level:")')
                write (summary_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
                do level_position = 2, level_count
                    selected_level_index = level_indices(level_position)
                    energy_hartree = shifted_eigenvalues(level_position) - shifted_eigenvalues(1)
                    ecm = energy_hartree*hartree_to_wavenumber_cm
                    eev = energy_hartree*hartree_to_ev
                    parity_label_index = (block_parity_sign + 3)/2
                    write (summary_output_unit, '(a4,1x,2a,3es23.14e3)') format_level_label(selected_level_index), &
                        format_j_label(block_two_j_plus_one), parity_labels(parity_label_index), &
                        & energy_hartree, ecm, eev
                end do
            end if
        end if
        return
        return
    end subroutine write_level_energies
end module rci_level_energies
