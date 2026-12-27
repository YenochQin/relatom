! Assemble a CI matrix and record the sparse entries used for diagonalization.
module assemble_ci_matrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_ci_matrix
contains

    subroutine assemble_ci_matrix(inverse_nuclear_mass, symmetry_block_index, block_cutoff, mpi_rank, mpi_process_count, &
        & is_restart, closed_shell_breit_shift, restart_header_status, csf_self_energies)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
        use eigenstate_expansions, only: hamiltonian_energy_shift
        use orbital_csf_basis, only: csf_count, orbital_count
        use ci_restart_units, only: restart_matrix_unit
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, block_stored_element_count, block_assembly_csf_count
        use rci_matrix_reuse, only: reuse_block, open_reuse_block, finish_reuse_block
        use mpi_reuse_checksum, only: verify_mpi_block_rows
        use hamiltonian_correction_flags, only: include_transverse_interaction
        use breit_core_occupations, only: breit_core_orbital_occupations
        use subshell_occupation_class, only: classify_subshell_occupation
        use ci_storage_plan, only: ci_timer,report_ci_restart
        use rci_restart_records, only: scan_rci_matrix_block, write_matrix_header

        use mpi_io_errors, only: abort_input_mpi
        use mpi_state, only: mpi_allreduce, mpi_bcast, mpi_comm_world, mpi_logical, mpi_lor

        ! Procedure interfaces
        use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index, block_cutoff
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        logical, intent(in) :: is_restart
        integer, intent(out) :: restart_header_status
        real(real64)  :: inverse_nuclear_mass
        real(real64), intent(out) :: closed_shell_breit_shift
        real(real64) :: csf_self_energies(*)

        ! Local declarations
        type(ci_timer) :: timer
        integer(int64) :: saved_entries
        integer :: restart_rows_read, io_status, local_row_count, first_unrestored_csf_index
        integer :: core_orbital_index
        integer :: occupation_csf_index
        type(reuse_block) :: cache
        integer :: mpi_return_code
        logical :: rank_has_saved_header, any_rank_has_saved_header, root_needs_assembly

        stored_matrix_element_count = 0
        hamiltonian_energy_shift    = 0.0_real64
        closed_shell_breit_shift  = 0.0_real64

        call timer%start(symmetry_block_index,mpi_rank)
        call scan_rci_matrix_block(restart_matrix_unit, symmetry_block_index, csf_count, block_cutoff, &
            mpi_rank, mpi_process_count, io_status, restart_rows_read, closed_shell_breit_shift, abort_input_mpi)

        saved_entries = stored_matrix_element_count
        call timer%mark("restart_scan")
        ! Count the rows assigned to this rank.

        local_row_count = (csf_count - mpi_rank - 1 + mpi_process_count)/mpi_process_count

        root_needs_assembly = .true.
        if (is_restart) then
            write (output_unit, "(a,i0,a,i0,a,i0,a)") "Rank ", mpi_rank, ": ", restart_rows_read, &
                " (total ", local_row_count, ") rows read from restart file"
            flush (output_unit)
            if (mpi_rank == 0) write (summary_output_unit, *) restart_rows_read, " (total ", local_row_count, &
                ") rows read from restart file"

            ! Decide once per block, before ranks with complete shards skip the row loop.
            if (mpi_rank == 0) root_needs_assembly = restart_rows_read < local_row_count
            call mpi_bcast(root_needs_assembly, 1, mpi_logical, 0, mpi_comm_world, mpi_return_code)
        end if

        ! The scan left us at the first unwritten record, including a clean EOF.
        if (io_status /= 0) then
            call write_matrix_header(restart_matrix_unit, csf_count, block_cutoff, mpi_rank, &
                mpi_process_count, abort_input_mpi)
        end if

        if (include_transverse_interaction .and. restart_rows_read < local_row_count) then
            do core_orbital_index = 1, orbital_count
                do occupation_csf_index = 1, csf_count
                    if (classify_subshell_occupation(core_orbital_index,occupation_csf_index) <= 0) exit
                end do
                breit_core_orbital_occupations(core_orbital_index) = merge(1, 0, occupation_csf_index > csf_count)
            end do
        end if
        ! All ranks enter package verification, including ranks with complete restart rows.
        call open_reuse_block(symmetry_block_index, csf_count, cache, verify_mpi_block_rows)
        if (restart_rows_read < local_row_count) then
            first_unrestored_csf_index = restart_rows_read*mpi_process_count + mpi_rank + 1
            ! Assemble the remaining rows of this symmetry block.
            call assemble_hamiltonian_block(mpi_rank, mpi_process_count, symmetry_block_index, block_cutoff, &
                closed_shell_breit_shift, first_unrestored_csf_index, &
                & stored_matrix_element_count, inverse_nuclear_mass, &
                csf_self_energies, cache, report_progress=mpi_rank == 0 .or. .not. root_needs_assembly)
        else
            block_stored_element_count = stored_matrix_element_count
            block_assembly_csf_count = csf_count
        end if

        call finish_reuse_block(cache, symmetry_block_index, mpi_rank)

        ! Even if only some ranks had saved rows, every rank must take the same reporting branch.
        rank_has_saved_header = io_status == 0
        call mpi_allreduce(rank_has_saved_header, any_rank_has_saved_header, 1, mpi_logical, mpi_lor, mpi_comm_world, &
            & mpi_return_code)
        restart_header_status = merge(0, io_status, any_rank_has_saved_header)
        if (mpi_rank == 0) then
            write (output_unit, "(a,i0,a,i0,a)") "Hamiltonian block ", symmetry_block_index, &
                " assembly complete (", csf_count, " CSFs)"
            flush (output_unit)
        end if

        call timer%mark("assemble_remaining")
        call report_ci_restart(symmetry_block_index,mpi_rank,io_status==0,local_row_count,restart_rows_read, &
            stored_matrix_element_count,saved_entries)
        return
    end subroutine assemble_ci_matrix
end module assemble_ci_matrix_interface
