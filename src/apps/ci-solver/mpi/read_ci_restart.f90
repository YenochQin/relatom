! Restore the CI calculation controls and radial state from the restart file.
module read_ci_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_restart
contains

    subroutine read_ci_restart
        use calculation_file_units, only: calculation_log_unit
        use hamiltonian_correction_flags, only: estimate_self_energy
        use ci_restart_units, only: restart_matrix_unit
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        use rci_restart_records, only: read_rci_restart_header
        use input_error_handling, only: fail_input_io
        use, intrinsic :: iso_fortran_env, only: int64
        use mpi_state, only: mpi_bcast, mpi_allreduce, mpi_comm_world, mpi_error_code, mpi_logical, mpi_lor, &
            mpi_integer, mpi_integer8, mpi_rank
        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)

        integer(int64) :: restart_run_id(2), root_restart_run_id(2)
        integer :: root_self_energy_cutoff
        logical :: shard_mismatch, requested_self_energy_setting

        call read_rci_restart_header(restart_matrix_unit, abort_input_mpi, restart_run_id)
        root_restart_run_id = restart_run_id
        call mpi_bcast(root_restart_run_id, size(root_restart_run_id), mpi_integer8, 0, mpi_comm_world, mpi_error_code)
        call mpi_allreduce(any(root_restart_run_id /= restart_run_id), shard_mismatch, 1, mpi_logical, mpi_lor, &
            & mpi_comm_world, mpi_error_code)
        if (shard_mismatch) call fail_input_io(0, restart_matrix_unit, "RCI restart shards belong to different runs", &
            & abort_input_mpi)
        root_self_energy_cutoff = self_energy_max_principal_n
        call mpi_bcast(root_self_energy_cutoff, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_allreduce(root_self_energy_cutoff /= self_energy_max_principal_n, shard_mismatch, 1, mpi_logical, mpi_lor, &
            mpi_comm_world, mpi_error_code)
        if (shard_mismatch) call fail_input_io(0, restart_matrix_unit, "RCI restart self-energy cutoff differs across shards", &
            abort_input_mpi)
        if (mpi_rank == 0) then
            requested_self_energy_setting = read_yes_no( &
                "Estimate contributions from the self-energy? (must match the saved matrix) (y/n)", abort_handler=terminal_abort)
        end if
        call mpi_bcast(requested_self_energy_setting, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        if (requested_self_energy_setting .neqv. estimate_self_energy) call fail_input_io(0, restart_matrix_unit, &
            "RCI restart self-energy setting differs from the saved matrix. Start a new RCI calculation.", abort_input_mpi)
        if (mpi_rank == 0) then
            if (estimate_self_energy) then
                write(calculation_log_unit,"(a)") "y            ! Estimate contributions from the self-energy?"
            else
                write(calculation_log_unit,"(a)") "n            ! Estimate contributions from the self-energy?"
            end if
        end if
    end subroutine read_ci_restart
end module read_ci_restart_interface
