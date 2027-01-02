! Compute the block energy shift and report the stored Hamiltonian statistics.
module assemble_ci_matrix_from_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_ci_matrix_from_restart
contains

    subroutine assemble_ci_matrix_from_restart(restart_header_status, max_rank_stored_element_count, closed_shell_breit_shift)
        ! Module dependencies
        use ci_report, only: report_ci_counts
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: block_matrix_element_cutoff, block_assembly_csf_count, block_stored_element_count
        use ci_assembly_counts, only: local_counts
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
            call report_ci_counts(local_counts,block_matrix_element_cutoff)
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
        write(summary_output_unit,'("CI_SHIFT_BITS ",i0,1x,z16.16)') block_assembly_csf_count, &
            transfer(hamiltonian_energy_shift,0_int64)
        write (summary_output_unit, '(2(1x,es24.16e3),1x,i0)') &
            hamiltonian_energy_shift, closed_shell_breit_shift, block_assembly_csf_count

        return
    end subroutine assemble_ci_matrix_from_restart
end module assemble_ci_matrix_from_restart_interface
