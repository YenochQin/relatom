! Layout-specific row ownership and restart output. Shared arithmetic lives in ci_hamiltonian_rows.
module assemble_hamiltonian_block_interface
    use iso_fortran_env, only: real64
    use orbital_csf_basis, only: csf_count
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices
    use ci_hamiltonian_rows, only: ci_block_assembly, start_block, assemble_row, account_row, finish_block
    use ci_restart_units, only: restart_matrix_unit
    use rci_restart_records, only: write_matrix_row
    use mpi_run_logging, only: csf_progress_reporter
    use mpi_io_errors, only: abort_input_mpi
    use rci_matrix_reuse, only: reuse_block
    implicit none (type, external)
    private
    public :: assemble_hamiltonian_block
contains
    subroutine assemble_hamiltonian_block(rank,ranks,block,cutoff,shift,first_row,inverse_mass, &
        self_energies,cache,report_progress)
        integer, intent(in) :: rank,ranks,block,cutoff,first_row
        real(real64), intent(in) :: inverse_mass,self_energies(*)
        real(real64), intent(inout) :: shift
        type(ci_block_assembly) :: state
        integer :: bra,entries
        type(reuse_block), intent(inout) :: cache
        logical, intent(in) :: report_progress
        type(csf_progress_reporter) :: progress

        call start_block(state,block,rank,ranks,inverse_mass)
        do bra=first_row,csf_count,ranks
            if (report_progress) call progress%report("Hamiltonian",block,bra,csf_count,reporting_rank=rank)
            call assemble_row(state,bra,cutoff,cache,self_energies,shift,entries)
            call write_matrix_row(restart_matrix_unit,block,bra,entries,shift,hamiltonian_values, &
                matrix_partner_indices,abort_input_mpi)
            call account_row(state,bra,entries)
        end do
        call finish_block(state)
    end subroutine
end module assemble_hamiltonian_block_interface
