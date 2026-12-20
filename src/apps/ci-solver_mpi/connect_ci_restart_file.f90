! Open and validate the CI restart file, or initialize its records for a new run.
module connect_ci_restart_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: connect_ci_restart_file
contains

    subroutine connect_ci_restart_file(state_name, nucleus_file_path, radial_file_path, block_labels, is_restart)
        ! Module dependencies
        use calculation_input_defaults, only: nondefault_options_flag
        use ci_restart_units, only: restart_matrix_unit
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use csf_block_cutoffs, only: csf_cutoff_by_block
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_logical, mpi_rank
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        use rci_restart_records, only: open_rci_restart_file
        use calculation_state_files, only: rci_restart_path

        ! Procedure interfaces
        use read_ci_restart_interface, only: read_ci_restart
        use read_ci_options_interface, only: read_ci_options

        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)
        integer :: storage_status

        ! Arguments
        character(*), intent(in) :: state_name
        character  :: nucleus_file_path*(*)
        character  :: radial_file_path*(*)
        character(len=8)  :: block_labels(*)

        logical, intent(out) :: is_restart

        ! Ask if this is a restart
        if (mpi_rank == 0) then
            if (nondefault_options_flag /= 0) then
                is_restart = read_yes_no("Restarting RCI90? (y/n)", abort_handler=terminal_abort)
            else
                is_restart = .false.
            end if

        end if
        call mpi_bcast (is_restart, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        call open_rci_restart_file(restart_matrix_unit, rci_restart_path(state_name, mpi_rank), is_restart, &
            mpi=.true., abort_handler=abort_input_mpi)
        ! Allocate the per-block CSF cutoffs for both new and restarted runs.
        allocate(csf_cutoff_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "connect_ci_restart_file: cannot allocate csf_cutoff_by_block"

        if (is_restart) then
            call read_ci_restart

        else

            call read_ci_options (nucleus_file_path, radial_file_path, block_labels)

        end if

        return
    end subroutine connect_ci_restart_file
end module connect_ci_restart_file_interface
