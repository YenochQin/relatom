module ci_assembly
    use calculation_file_units, only: summary_output_unit
    use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use orbital_csf_basis, only: csf_count
    use ci_restart_units, only: restart_matrix_unit
    use sparse_hamiltonian_storage, only: stored_matrix_element_count, block_stored_element_count, block_assembly_csf_count
    use rci_restart_records, only: scan_rci_matrix_block, write_matrix_header

    use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
    implicit none (type, external)
    private
    public :: read_rows, finish_rows

    type, public :: restart_rows
        integer :: total,restored,status
    end type
contains
    subroutine read_rows(rows,symmetry_block_index,block_cutoff,mpi_rank,mpi_process_count,closed_shell_breit_shift)
        type(restart_rows), intent(out) :: rows
        integer, intent(in) :: symmetry_block_index,block_cutoff,mpi_rank,mpi_process_count
        real(real64), intent(out) :: closed_shell_breit_shift

        stored_matrix_element_count = 0
        hamiltonian_energy_shift    = 0.0_real64
        closed_shell_breit_shift  = 0.0_real64

        call scan_rci_matrix_block(restart_matrix_unit, symmetry_block_index, csf_count, block_cutoff, &
            mpi_rank, mpi_process_count, rows%status, rows%restored, closed_shell_breit_shift)

        rows%total = (csf_count - mpi_rank - 1 + mpi_process_count)/mpi_process_count
    end subroutine read_rows

    subroutine finish_rows(rows,inverse_nuclear_mass, symmetry_block_index, block_cutoff, mpi_rank, mpi_process_count, &
        & closed_shell_breit_shift, restart_header_status, csf_self_energies)
        type(restart_rows), intent(in) :: rows
        ! Arguments
        integer, intent(in) :: symmetry_block_index, block_cutoff
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        integer, intent(out) :: restart_header_status
        real(real64)  :: inverse_nuclear_mass
        real(real64), intent(inout) :: closed_shell_breit_shift
        real(real64) :: csf_self_energies(*)

        integer :: first_unrestored_csf_index

        ! Report how many assigned rows were recovered.

        write (output_unit, "(i0,a,i0,a)") rows%restored, " (total ", rows%total, ") rows read from restart file"
        if (mpi_rank == 0) write (summary_output_unit, *) rows%restored, " (total ", rows%total, &
            ") rows read from restart file"

        ! The scan left us at the first unwritten record, including a clean EOF.
        if (rows%status /= 0) then
            call write_matrix_header(restart_matrix_unit, csf_count, block_cutoff, mpi_rank, &
                mpi_process_count)
        end if

        if (rows%restored < rows%total) then
            first_unrestored_csf_index = rows%restored*mpi_process_count + mpi_rank + 1
            ! Assemble the remaining rows of this symmetry block.
            call assemble_hamiltonian_block(mpi_rank, mpi_process_count, symmetry_block_index, block_cutoff, &
                closed_shell_breit_shift, first_unrestored_csf_index, &
                & stored_matrix_element_count, inverse_nuclear_mass, &
                csf_self_energies)
        else
            block_stored_element_count = stored_matrix_element_count
            block_assembly_csf_count = csf_count
        end if

        restart_header_status = rows%status
    end subroutine finish_rows
end module ci_assembly
