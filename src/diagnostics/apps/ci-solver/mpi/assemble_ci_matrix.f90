module assemble_ci_matrix_interface
    use iso_fortran_env, only: real64, int64
    use ci_assembly, only: restart_rows, read_rows, finish_rows
    use assemble_ci_matrix_from_restart_interface, only: assemble_ci_matrix_from_restart
    use sparse_hamiltonian_storage, only: stored_matrix_element_count
    use ci_row_output, only: select_row_output, complete_row_output
    use ci_profile, only: ci_timer, report_ci_restart
    implicit none (type, external)
    private
    public :: assemble_ci_matrix
contains
    subroutine assemble_ci_matrix(inverse_nuclear_mass, symmetry_block_index, block_cutoff, mpi_rank, mpi_process_count, &
        & is_restart, closed_shell_breit_shift, restart_header_status, csf_self_energies,maximum)
        ! Arguments
        integer, intent(in) :: symmetry_block_index, block_cutoff
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        logical, intent(in) :: is_restart
        integer, intent(out) :: restart_header_status
        real(real64), intent(in) :: inverse_nuclear_mass
        real(real64), intent(out) :: closed_shell_breit_shift
        real(real64) :: csf_self_energies(*)

        integer(int64), intent(out) :: maximum
        type(restart_rows) :: rows
        type(ci_timer) :: timer
        integer(int64) :: saved_entries

        call timer%start(symmetry_block_index,mpi_rank)
        call select_row_output()
        call read_rows(rows,symmetry_block_index,block_cutoff,mpi_rank,mpi_process_count,closed_shell_breit_shift)
        saved_entries = stored_matrix_element_count
        call timer%mark("restart_scan")
        call finish_rows(rows,inverse_nuclear_mass, symmetry_block_index, block_cutoff, mpi_rank, mpi_process_count, &
            & is_restart, closed_shell_breit_shift, restart_header_status, csf_self_energies)
        call timer%mark("assemble_remaining")
        call complete_row_output(symmetry_block_index,mpi_rank,mpi_process_count)
        call report_ci_restart(symmetry_block_index,mpi_rank,rows%status==0,rows%total,rows%restored, &
            stored_matrix_element_count,saved_entries)
        call timer%start(symmetry_block_index,mpi_rank)
        call assemble_ci_matrix_from_restart(restart_header_status,maximum,closed_shell_breit_shift)
        call timer%mark("assembly_summary")
    end subroutine assemble_ci_matrix
end module assemble_ci_matrix_interface
