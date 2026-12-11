! Assemble and solve Hamiltonian blocks using the current radial orbitals.
module solve_hamiltonian_blocks_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_hamiltonian_blocks
contains

    ! Determine each ASF's symmetry and choose its eigenvector sign by the dominant CSF.
    subroutine solve_hamiltonian_blocks (unused_core_subshell_count, max_orbital_two_j)
        ! Module dependencies
        use calculation_file_units, only: mixing_output_unit, summary_output_unit
        use mixing_file_format, only: write_mixing_block, close_mixing_stream
        use, intrinsic :: iso_fortran_env, only: real64, int64, error_unit, output_unit
        use mpi_shared_csf_descriptors, only: release_shared_csf
        use grasp_parameters,   only: max_orbitals
        use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use atomic_calculation_state, only: hartree_to_ev, hartree_to_wavenumber_cm, requested_level_indices
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use orbital_csf_basis, only: csf_count, orbital_count
        use selected_level_indices, only: active_level_indices, active_level_count, highest_active_level_index
        use radial_wavefunctions, only: max_orbitals, current_radial_orbitals
        use rci_matrix_reuse, only: record_reuse_self_energy
        use ci_restart_units, only: restart_matrix_unit
        use rci_prerun_settings, only: prerun_stage
        use scf_previous_eigenvectors, only: previous_csf_mixing_coefficients
        use csf_block_cutoffs, only: active_csf_cutoffs, csf_cutoff_by_block
        use distributed_slater_integrals, only: local_slater_integral_indices, local_slater_integral_values
        use coulomb_integral_table, only: coulomb_integral_indices, coulomb_integral_count, coulomb_integral_values
        use breit_integral_tables, only: breit_integral_counts, breit_integral_indices_1, breit_integral_indices_2, &
            breit_integral_indices_3, breit_integral_indices_4, breit_integral_indices_5, breit_integral_indices_6, &
            breit_integral_values_1, breit_integral_values_2, breit_integral_values_3, breit_integral_values_4, &
            breit_integral_values_5, breit_integral_values_6
        use vacuum_polarization_integral_table, only: vacuum_polarization_integral_indices, &
            vacuum_polarization_integral_count, vacuum_polarization_integral_values
        use kinetic_energy_integral_table, only: kinetic_integral_indices, kinetic_integral_count, kinetic_integral_values
        use vinti_integral_table, only: vinti_integral_indices, vinti_integral_count, vinti_integral_values
        use rci_matrix_file_position, only: nposition

        ! Procedure interfaces
        use prepare_correction_integral_tables_interface, only: prepare_correction_integral_tables

        ! Module dependencies
        use mpi_csf_block_input, only: load_csf_block_mpi

        ! Procedure interfaces
        use tabulate_self_energy_integrals_interface, only: tabulate_self_energy_integrals
        use assemble_ci_matrix_interface, only: assemble_ci_matrix
        use assemble_ci_matrix_from_restart_interface, only: assemble_ci_matrix_from_restart

        ! Module dependencies
        use csf_quantum_queries, only: csf_occupation

        ! Procedure interfaces
        use diagonalize_hamiltonian_block_interface, only: diagonalize_hamiltonian_block
        use rci_level_energies, only: write_level_energies
        use read_ci_level_selection_interface, only: read_ci_level_selection
        use build_qed_self_energy_interface, only: build_qed_self_energy

        ! Module dependencies
        use mpi_state, only: mpi_process_count, mpi_rank
        use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: unused_core_subshell_count
        integer,  intent(in):: max_orbital_two_j

        ! Local declarations
        integer :: storage_status
        real(real64) :: orbital_self_energy_integrals(max_orbitals)
        real(real64) :: inverse_nuclear_mass, closed_shell_breit_shift, energy_hartree, energy_wavenumber, energy_ev, &
            & self_energy_shift
        real(real64), pointer :: csf_self_energies(:), orbital_occupation_weights(:), corrected_level_energies(:)
        integer(int64) :: max_rank_stored_element_count
        integer :: block_two_j_plus_one, block_parity_sign
        integer :: previous_block_index, local_csf_record_count, level_index, coefficient_csf_index, orbital_index
        integer :: restart_header_status, selected_level_offset, symmetry_block_index, csf_index, parity_label_index
        ! Initialize the state shared by the symmetry blocks.
        call prepare_correction_integral_tables (max_orbital_two_j, inverse_nuclear_mass)

        ! Loop over blocks
        selected_level_offset = 0

        do symmetry_block_index = 1, symmetry_block_count
            csf_count    =   csf_counts_by_block(symmetry_block_index)
            active_level_count   =   eigenvector_counts_by_block(symmetry_block_index)
            highest_active_level_index = highest_selected_level_by_block(symmetry_block_index)
            active_csf_cutoffs(1)  = csf_cutoff_by_block(symmetry_block_index)

            ! Skip the fixed restart header and two radial records per orbital.
            nposition = 7 + orbital_count + orbital_count
            do previous_block_index = 1, symmetry_block_index - 1
                local_csf_record_count = (csf_counts_by_block(previous_block_index) - mpi_rank - 1 + mpi_process_count) / &
                    & mpi_process_count
                if (csf_counts_by_block(previous_block_index) < mpi_process_count) local_csf_record_count = &
                    & csf_counts_by_block(previous_block_index) / (mpi_rank+1)
                nposition = nposition + local_csf_record_count + 1
            end do

            ! Each rank must have at least one row in this block.
            if (mpi_process_count > csf_count)                                          &
                call fail_input_io_mpi(0,0,"RCI requires at least one CSF per rank in every block")

            ! Collect the requested eigenpair indices for this block.
            if (active_level_count > 0) then
                allocate(active_level_indices(active_level_count), stat=storage_status)
                if (storage_status /= 0) error stop "solve_hamiltonian_blocks: cannot allocate active_level_indices"
                do level_index = 1, active_level_count
                    active_level_indices(level_index) = requested_level_indices(level_index+selected_level_offset)
                end do
                selected_level_offset = selected_level_offset + active_level_count
            end if

            allocate(csf_self_energies(csf_count), stat=storage_status)
            if (storage_status /= 0) error stop "solve_hamiltonian_blocks: cannot allocate csf_self_energies"
            allocate(orbital_occupation_weights(orbital_count), stat=storage_status)
            if (storage_status /= 0) error stop "solve_hamiltonian_blocks: cannot allocate orbital_occupation_weights"
            do csf_index=1,csf_count
                csf_self_energies(csf_index) = 0.0
            end do

            call load_csf_block_mpi (symmetry_block_index)

            if (estimate_self_energy) then
                if (mpi_rank == 0) then
                    write (output_unit, *)  "Entering QED ..."

                    write (summary_output_unit,*)
                    write (summary_output_unit,*) " Self Energy Corrections: "
                    write (summary_output_unit,*)
                end if
                call tabulate_self_energy_integrals (orbital_self_energy_integrals)
                call record_reuse_self_energy(symmetry_block_index, orbital_self_energy_integrals)
                do csf_index = 1, csf_count
                    self_energy_shift = 0.0_real64
                    do orbital_index = 1,orbital_count
                        self_energy_shift = self_energy_shift+csf_occupation &
                            & (orbital_index,csf_index)*orbital_self_energy_integrals(orbital_index)
                    end do
                    csf_self_energies(csf_index) = self_energy_shift
                end do

                if (mpi_rank == 0) then
                    write (summary_output_unit,*)
                    write (summary_output_unit,*) "Self-energy corrections estimated"       &
                        //" --- these will influence the data"
                    write (summary_output_unit,*) " in the RCI92 MIXing coefficients File."
                end if
            end if

            if (active_level_count <= 0) then

                ! Write the complete restart block even when no eigenpairs were requested.
                call assemble_ci_matrix (inverse_nuclear_mass, symmetry_block_index, mpi_rank, mpi_process_count, &
                    & closed_shell_breit_shift, restart_header_status,&
                    csf_self_energies)
                call assemble_ci_matrix_from_restart (restart_header_status, max_rank_stored_element_count, &
                    & closed_shell_breit_shift)
            else
                call assemble_ci_matrix (inverse_nuclear_mass, symmetry_block_index, mpi_rank, mpi_process_count, &
                    & closed_shell_breit_shift, restart_header_status,   &
                    csf_self_energies)
                call assemble_ci_matrix_from_restart (restart_header_status, max_rank_stored_element_count, &
                    & closed_shell_breit_shift)
                ! Manage the prerun mixing coefficients.
                if (prerun_stage == 1) &
                    allocate(previous_csf_mixing_coefficients(int(csf_count,int64)*active_level_count))
                if (prerun_stage == 2) deallocate(previous_csf_mixing_coefficients)

                call diagonalize_hamiltonian_block (block_two_j_plus_one, block_parity_sign, max_rank_stored_element_count, &
                    dense_initial_csf_limit=2000, per_rank_matrix_element_limit=268435456)
                if (mpi_rank == 0) then
                    ! Restore the closed-shell Breit shift for multi-CSF blocks. The one-CSF energy uses the block shift directly.
                    if (csf_count > 1) then
                        do level_index = 1, active_level_count
                            shifted_eigenvalues(level_index) = shifted_eigenvalues(level_index) + closed_shell_breit_shift
                        end do
                    end if

                    call write_level_energies &
                        & (hamiltonian_energy_shift,shifted_eigenvalues,block_two_j_plus_one,block_parity_sign, &
                        active_level_indices,active_level_count,3)
                    call read_ci_level_selection (block_two_j_plus_one, block_parity_sign)

                    ! Write eigenpairs and absolute energies to the indexed CI mixing stream.
                    call write_mixing_block(mixing_output_unit, symmetry_block_index, &
                        active_level_indices(:active_level_count), &
                        hamiltonian_energy_shift + shifted_eigenvalues(:active_level_count), &
                        csf_mixing_coefficients(:int(csf_count,int64)*active_level_count), abort_input_mpi)

                    write (output_unit, *)  "RCI90 MIXing coefficients File generated."
                end if
                ! Save the mixing coefficients from the prerun
                if (prerun_stage == 1) then
                    do level_index = 1, active_level_count
                        do coefficient_csf_index = 1, csf_count
                            previous_csf_mixing_coefficients(coefficient_csf_index+(level_index-1)*csf_count) = &
                                & csf_mixing_coefficients(coefficient_csf_index+(level_index-1)*csf_count)
                        end do
                    end do
                end if
                ! Estimate diagonal self-energy corrections; the stored
                ! eigenvalues and eigenvectors are not modified by these
                ! estimates
                if (.not.estimate_self_energy) then
                    if (mpi_rank == 0)            write (output_unit, *)  "Entering QED ..."
                    allocate(corrected_level_energies(active_level_count), stat=storage_status)
                    if (storage_status /= 0) error stop "solve_hamiltonian_blocks: cannot allocate corrected_level_energies"
                    if (mpi_rank == 0) then
                        write (summary_output_unit,*)
                        write (summary_output_unit,*) " Self Energy Corrections: "
                        write (summary_output_unit,*)
                        write (summary_output_unit,'(" Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV")')
                        write (summary_output_unit,*)
                    end if
                    do level_index = 1, active_level_count
                        call build_qed_self_energy (level_index,orbital_self_energy_integrals,orbital_occupation_weights)
                        self_energy_shift = 0.0_real64
                        csf_index = active_level_indices(level_index)
                        do orbital_index = 1,orbital_count
                            self_energy_shift = &
                                & self_energy_shift + orbital_occupation_weights(orbital_index) &
                                & *orbital_self_energy_integrals(orbital_index)
                        end do
                        corrected_level_energies(level_index) = shifted_eigenvalues(level_index)+self_energy_shift
                        energy_hartree = self_energy_shift
                        energy_wavenumber = energy_hartree*hartree_to_wavenumber_cm
                        energy_ev = energy_hartree*hartree_to_ev
                        parity_label_index = (block_parity_sign+3)/2
                        if (mpi_rank == 0)                                           &
                            write (summary_output_unit,'(1i3,2x,2a,3es23.14e3)') &
                                & level_index,format_j_label(block_two_j_plus_one), &
                            & parity_labels(parity_label_index),energy_hartree, &
                            & energy_wavenumber,energy_ev
                    end do
                    if (mpi_rank == 0) then
                        write (summary_output_unit,*)
                        write (summary_output_unit,*) "Self-energy corrections estimated"           &
                            //" --- these do not influence the data"
                        write (summary_output_unit,*) " in the RCI92 MIXing coefficients File."
                        call write_level_energies &
                            & (hamiltonian_energy_shift, corrected_level_energies, block_two_j_plus_one, &
                            block_parity_sign, active_level_indices, &
                            active_level_count, mode=0)
                    end if
                    if (associated(corrected_level_energies)) then
                        deallocate(corrected_level_energies)
                    else
                        write(error_unit,'(a)') "solve_hamiltonian_blocks: corrected_level_energies is not allocated"
                    end if
                end if

                if (associated(active_level_indices)) then
                    deallocate(active_level_indices)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: active_level_indices is not allocated"
                end if
                deallocate(shifted_eigenvalues)
                deallocate(csf_mixing_coefficients)

            end if

            call release_shared_csf()
            if (associated(csf_self_energies)) then
                deallocate(csf_self_energies)
            else
                write(error_unit,'(a)') "solve_hamiltonian_blocks: csf_self_energies is not allocated"
            end if
            if (associated(orbital_occupation_weights)) then
                deallocate(orbital_occupation_weights)
            else
                write(error_unit,'(a)') "solve_hamiltonian_blocks: orbital_occupation_weights is not allocated"
            end if

        end do
        ! Finalize the CI mixing stream and close the local restart file.
        if (mpi_rank == 0) call close_mixing_stream(mixing_output_unit, abort_input_mpi)
        close (restart_matrix_unit)
        ! ...Clean up
        if (associated(csf_counts_by_block)) then
            deallocate(csf_counts_by_block)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: csf_counts_by_block is not allocated"
        end if
        if (associated(eigenvector_counts_by_block)) then
            deallocate(eigenvector_counts_by_block)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: eigenvector_counts_by_block is not allocated"
        end if
        if (associated(highest_selected_level_by_block)) then
            deallocate(highest_selected_level_by_block)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: highest_selected_level_by_block is not allocated"
        end if
        if (associated(csf_cutoff_by_block)) then
            deallocate(csf_cutoff_by_block)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: csf_cutoff_by_block is not allocated"
        end if
        if (allocated(requested_level_indices)) then
            deallocate(requested_level_indices)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: requested_level_indices is not allocated"
        end if

        if (associated(local_slater_integral_values)) then
            deallocate(local_slater_integral_values)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: local_slater_integral_values is not allocated"
        end if
        if (associated(local_slater_integral_indices)) then
            deallocate(local_slater_integral_indices)
        else
            write(error_unit,'(a)') "solve_hamiltonian_blocks: local_slater_integral_indices is not allocated"
        end if
        ! Release the Dirac-Coulomb integral lists.
        if (coulomb_integral_count > 0) then
            if (allocated(coulomb_integral_indices)) then
                deallocate(coulomb_integral_indices)
            else
                write(error_unit,'(a)') "solve_hamiltonian_blocks: coulomb_integral_indices is not allocated"
            end if
            if (allocated(coulomb_integral_values)) then
                deallocate(coulomb_integral_values)
            else
                write(error_unit,'(a)') "solve_hamiltonian_blocks: coulomb_integral_values is not allocated"
            end if
        end if
        ! Release the Breit integral lists.
        if (include_transverse_interaction) then
            if (breit_integral_counts(1) > 0) then
                if (allocated(breit_integral_indices_1)) then
                    deallocate(breit_integral_indices_1)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_indices_1 is not allocated"
                end if
                if (allocated(breit_integral_values_1)) then
                    deallocate(breit_integral_values_1)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_values_1 is not allocated"
                end if
            end if
            if (breit_integral_counts(2) > 0) then
                if (allocated(breit_integral_indices_2)) then
                    deallocate(breit_integral_indices_2)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_indices_2 is not allocated"
                end if
                if (allocated(breit_integral_values_2)) then
                    deallocate(breit_integral_values_2)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_values_2 is not allocated"
                end if
            end if
            if (breit_integral_counts(3) > 0) then
                if (allocated(breit_integral_indices_3)) then
                    deallocate(breit_integral_indices_3)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_indices_3 is not allocated"
                end if
                if (allocated(breit_integral_values_3)) then
                    deallocate(breit_integral_values_3)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_values_3 is not allocated"
                end if
            end if
            if (breit_integral_counts(4) > 0) then
                if (allocated(breit_integral_indices_4)) then
                    deallocate(breit_integral_indices_4)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_indices_4 is not allocated"
                end if
                if (allocated(breit_integral_values_4)) then
                    deallocate(breit_integral_values_4)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_values_4 is not allocated"
                end if
            end if
            if (breit_integral_counts(5) > 0) then
                if (allocated(breit_integral_indices_5)) then
                    deallocate(breit_integral_indices_5)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_indices_5 is not allocated"
                end if
                if (allocated(breit_integral_values_5)) then
                    deallocate(breit_integral_values_5)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_values_5 is not allocated"
                end if
            end if
            if (breit_integral_counts(6) > 0) then
                if (allocated(breit_integral_indices_6)) then
                    deallocate(breit_integral_indices_6)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_indices_6 is not allocated"
                end if
                if (allocated(breit_integral_values_6)) then
                    deallocate(breit_integral_values_6)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: breit_integral_values_6 is not allocated"
                end if
            end if
        end if
        ! Release the nuclear-motion integral lists.
        if (include_normal_mass_shift) then
            if (kinetic_integral_count > 0) then
                if (allocated(kinetic_integral_indices)) then
                    deallocate(kinetic_integral_indices)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: kinetic_integral_indices is not allocated"
                end if
                if (allocated(kinetic_integral_values)) then
                    deallocate(kinetic_integral_values)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: kinetic_integral_values is not allocated"
                end if
            end if
        end if
        if (include_specific_mass_shift) then
            if (vinti_integral_count > 0) then
                if (allocated(vinti_integral_indices)) then
                    deallocate(vinti_integral_indices)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: vinti_integral_indices is not allocated"
                end if
                if (allocated(vinti_integral_values)) then
                    deallocate(vinti_integral_values)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: vinti_integral_values is not allocated"
                end if
            end if
        end if
        ! Release the vacuum-polarization integral list.
        if (include_vacuum_polarization) then
            if (vacuum_polarization_integral_count > 0) then
                if (allocated(vacuum_polarization_integral_indices)) then
                    deallocate(vacuum_polarization_integral_indices)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: vacuum_polarization_integral_indices is not allocated"
                end if
                if (allocated(vacuum_polarization_integral_values)) then
                    deallocate(vacuum_polarization_integral_values)
                else
                    write(error_unit,'(a)') "solve_hamiltonian_blocks: vacuum_polarization_integral_values is not allocated"
                end if
            end if
        end if

        deallocate(current_radial_orbitals)

        return

    end subroutine solve_hamiltonian_blocks
end module solve_hamiltonian_blocks_interface
