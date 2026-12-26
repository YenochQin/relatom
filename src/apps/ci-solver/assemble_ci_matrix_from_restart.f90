! Compute the block energy shift and report the stored Hamiltonian statistics.
module assemble_ci_matrix_from_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_ci_matrix_from_restart
contains

    subroutine assemble_ci_matrix_from_restart(restart_header_status, max_rank_stored_element_count, closed_shell_breit_shift)
        ! Module dependencies
        use ci_report, only: report_ci_integrals
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: block_matrix_element_cutoff, block_assembly_csf_count, &
            block_coulomb_one_body_coefficient_count, block_coulomb_one_body_integral_count, &
            block_breit_core_coefficient_count, block_coulomb_two_body_coefficient_count, block_slater_integral_count, &
            block_stored_element_count, block_kinetic_integral_count, block_breit_coefficient_count, &
            block_breit_integral_counts, block_vinti_integral_count, block_vacuum_polarization_integral_count
        use hamiltonian_correction_flags, only: include_normal_mass_shift, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use eigenstate_expansions, only: hamiltonian_energy_shift
        implicit none (type, external)

        ! Arguments
        integer, intent(in)        :: restart_header_status
        integer(int64), intent(out) :: max_rank_stored_element_count
        real(real64), intent(in)   :: closed_shell_breit_shift

        ! Local declarations
        real(real64) :: matrix_density
        integer(int64) :: block_size
        ! Report integral counts only when the block was assembled in this run.
        if (restart_header_status /= 0) then
            call report_ci_integrals(block_coulomb_one_body_integral_count, block_slater_integral_count)
            write (summary_output_unit, '("block_matrix_element_cutoff = ",es18.10e3)') block_matrix_element_cutoff
            write (summary_output_unit, '("Dirac-Coulomb one-electron radial integrals:",1i8)') &
                block_coulomb_one_body_integral_count
            write (summary_output_unit, '("One-electron angular coefficients above the cutoff: ",1i8)') &
                block_coulomb_one_body_coefficient_count
            write (summary_output_unit, '("Coulomb two-electron radial integrals: ",1i8)') block_slater_integral_count
            write (summary_output_unit, '("Two-electron angular coefficients above the cutoff: ",1i8)') &
                block_coulomb_two_body_coefficient_count
            if (include_transverse_interaction) then
                write (summary_output_unit, '("Transverse two-electron radial integrals by type: "/,6i8)') &
                    block_breit_integral_counts
                write (summary_output_unit, '("Breit coefficients above the cutoff: ",1i8)') block_breit_coefficient_count
                write (summary_output_unit, '("Closed-shell Breit coefficients above the cutoff: ",1i8)') &
                    block_breit_core_coefficient_count
            end if
            if (include_vacuum_polarization) write (summary_output_unit, '("Vacuum polarisation integrals: ",1i8)') &
                block_vacuum_polarization_integral_count
            if (include_normal_mass_shift) write (summary_output_unit, '("Kinetic energy integrals: ",1i8)') &
                block_kinetic_integral_count
            if (include_specific_mass_shift) write (summary_output_unit, '("Vinti integrals: ",1i8)') block_vinti_integral_count
        else
            write (summary_output_unit, *) "Restart mode --- no report on radial integrals"
        end if

        ! The stored diagonal excludes the constant closed-shell Breit shift.

        max_rank_stored_element_count = block_stored_element_count

        block_size = block_assembly_csf_count
        matrix_density = real(block_stored_element_count, real64) / real(block_size*(block_size+1_int64)/2_int64, real64)

        hamiltonian_energy_shift = hamiltonian_energy_shift/real(block_assembly_csf_count, kind=real64) + closed_shell_breit_shift

        write (summary_output_unit, '("Stored lower-triangle Hamiltonian elements: ",i0)') &
            block_stored_element_count
        write (summary_output_unit, '("Density of the H(amiltonian) matrix: ",es23.15e3)') matrix_density
        write (summary_output_unit, *)
        write (summary_output_unit, '("Average energy = ",es20.12e3," Hartrees.")') hamiltonian_energy_shift
        write (summary_output_unit, '(2(1x,es24.16e3),1x,i0)') &
            hamiltonian_energy_shift, closed_shell_breit_shift, block_assembly_csf_count

        return
    end subroutine assemble_ci_matrix_from_restart
end module assemble_ci_matrix_from_restart_interface
