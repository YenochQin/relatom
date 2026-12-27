! Assemble a CI matrix and record the sparse entries used for diagonalization.
module assemble_ci_matrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_ci_matrix
contains

    subroutine assemble_ci_matrix(inverse_nuclear_mass, symmetry_block_index, block_cutoff, mpi_rank, mpi_process_count, &
        & closed_shell_breit_shift, restart_header_status, csf_self_energies)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
        use eigenstate_expansions, only: hamiltonian_energy_shift
        use orbital_csf_basis, only: csf_count
        use ci_restart_units, only: restart_matrix_unit
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, block_stored_element_count, block_assembly_csf_count
        use ci_storage_plan, only: ci_timer,report_ci_restart
        use rci_restart_records, only: scan_rci_matrix_block, write_matrix_header

        ! Procedure interfaces
        use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index, block_cutoff
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        integer, intent(out) :: restart_header_status
        real(real64)  :: inverse_nuclear_mass
        real(real64), intent(out) :: closed_shell_breit_shift
        real(real64) :: csf_self_energies(*)

        ! Local declarations
        type(ci_timer) :: timer
        integer(int64) :: saved_entries
        integer :: restart_rows_read, io_status, local_row_count, first_unrestored_csf_index

        stored_matrix_element_count = 0
        hamiltonian_energy_shift    = 0.0_real64
        closed_shell_breit_shift  = 0.0_real64

        call timer%start(symmetry_block_index,mpi_rank)
        call scan_rci_matrix_block(restart_matrix_unit, symmetry_block_index, csf_count, block_cutoff, &
            mpi_rank, mpi_process_count, io_status, restart_rows_read, closed_shell_breit_shift)

        saved_entries = stored_matrix_element_count
        call timer%mark("restart_scan")
        ! Count the rows assigned to this rank.

        local_row_count = (csf_count - mpi_rank - 1 + mpi_process_count)/mpi_process_count

        ! Report how many assigned rows were recovered.

        write (output_unit, "(i0,a,i0,a)") restart_rows_read, " (total ", local_row_count, ") rows read from restart file"
        if (mpi_rank == 0) write (summary_output_unit, *) restart_rows_read, " (total ", local_row_count, &
            ") rows read from restart file"

        ! The scan left us at the first unwritten record, including a clean EOF.
        if (io_status /= 0) then
            call write_matrix_header(restart_matrix_unit, csf_count, block_cutoff, mpi_rank, &
                mpi_process_count)
        end if

        if (restart_rows_read < local_row_count) then
            first_unrestored_csf_index = restart_rows_read*mpi_process_count + mpi_rank + 1
            ! Assemble the remaining rows of this symmetry block.
            call assemble_hamiltonian_block(mpi_rank, mpi_process_count, symmetry_block_index, block_cutoff, &
                closed_shell_breit_shift, first_unrestored_csf_index, &
                & stored_matrix_element_count, inverse_nuclear_mass, &
                csf_self_energies)
        else
            block_stored_element_count = stored_matrix_element_count
            block_assembly_csf_count = csf_count
        end if

        restart_header_status = io_status

        call timer%mark("assemble_remaining")
        call report_ci_restart(symmetry_block_index,mpi_rank,io_status==0,local_row_count,restart_rows_read, &
            stored_matrix_element_count,saved_entries)
        return
    end subroutine assemble_ci_matrix
end module assemble_ci_matrix_interface
