! Restore the CI calculation controls and radial state from the restart file.
module read_ci_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_restart
contains

    subroutine read_ci_restart
        use mpi_relativity, only: verify_relativity
        use hamiltonian_correction_flags, only: estimate_self_energy
        use ci_restart_units, only: restart_matrix_unit
        use application_config, only: cfg_flag, config_error
        use rci_restart_records, only: read_rci_restart_header
        use mpi_io_errors, only: abort_input_mpi
        use iso_fortran_env, only: int64
        implicit none (type, external)
        integer(int64) :: restart_run_id(2)

        call read_rci_restart_header(restart_matrix_unit, abort_input_mpi, restart_run_id, verify_set)
        call verify_relativity()
        if (cfg_flag("self_energy") .neqv. estimate_self_energy) &
            call config_error("self_energy","restart setting differs from saved matrix")
    end subroutine read_ci_restart

    subroutine verify_set(restart_run_id, self_energy_max_principal_n)
        use ci_restart_units, only: restart_matrix_unit
        use input_error_handling, only: fail_input_io
        use, intrinsic :: iso_fortran_env, only: int64
        use mpi_state, only: mpi_bcast, mpi_allreduce, mpi_comm_world, mpi_error_code, mpi_logical, mpi_lor, mpi_integer, &
            mpi_integer8
        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)

        integer(int64), intent(in) :: restart_run_id(2)
        integer, intent(in) :: self_energy_max_principal_n
        integer(int64) :: root_restart_run_id(2)
        integer :: root_self_energy_cutoff
        logical :: shard_mismatch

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
    end subroutine verify_set
end module read_ci_restart_interface
