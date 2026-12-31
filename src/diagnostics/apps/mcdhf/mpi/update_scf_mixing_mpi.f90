module update_scf_mixing_mpi_interface
    use iso_fortran_env, only: real64
    use eol_weights, only: normalized_eol_weights
    use orbital_csf_basis, only: orbital_count
    use atomic_calculation_state, only: selected_level_count
    use scf_iteration_state, only: level_average_weights,orbital_occupation_weights
    use scf_mixing_values, only: local_occupation,mix_energy
    use mpi_state, only: mpi_rank,mpi_process_count,mpi_allreduce,mpi_sum,mpi_double_precision,mpi_comm_world
    use mpi_io_errors, only: check_mpi_status
    use scf_detail, only: detailed_scf
    use scf_report, only: report_details
    use iso_fortran_env, only: int64
    use solver_memory, only: solver_requirements
    use mpi_solver_memory, only: check_mpi_solver
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_davidson_checks, only: diagnostics_enabled, compare_batch
    use eigenstate_expansions, only: csf_mixing_coefficients,shifted_eigenvalues
    implicit none (type, external)
    private
    public :: update_scf_mixing_mpi
contains
    subroutine update_scf_mixing_mpi(weighted_average_energy)
        real(real64), intent(out) :: weighted_average_energy
        integer :: orbital
        real(real64) :: local
        integer :: mpi_status
        ! Observe the actual SCF inputs after phasing, damping and Schmidt projection.
        if (diagnostics_enabled()) then
            block
                real(real64), allocatable :: reference(:)
                real(real64) :: difference
                integer :: count, status
                count = size(csf_mixing_coefficients)
                call check_mpi_solver(solver_requirements(stage='mixing_check', &
                    assembly=8_int64*max(count,selected_level_count)),0)
                allocate(reference(max(count,selected_level_count)),stat=status)
                if (status /= 0) call fail_input_io_mpi(status,-1,"SCF mixing comparison")
                if (mpi_rank == 0) reference(:count) = csf_mixing_coefficients
                call compare_batch(count,1,csf_mixing_coefficients,reference,"scf_coefficients",0,difference)
                if (mpi_rank == 0) reference(:selected_level_count) = shifted_eigenvalues
                call compare_batch(selected_level_count,1,shifted_eigenvalues,reference,"scf_energies",0,difference)
            end block
        end if
        call normalized_eol_weights(level_average_weights(:selected_level_count))
        do orbital=1,orbital_count
            local=local_occupation(orbital,mpi_rank,mpi_process_count)
            call mpi_allreduce(local,orbital_occupation_weights(orbital),1,mpi_double_precision,mpi_sum,mpi_comm_world,mpi_status)
            call check_mpi_status(mpi_status,"SCF occupation")
        end do
        call mix_energy(weighted_average_energy,mpi_rank)
        if (mpi_rank==0.and.detailed_scf) call report_details()
    end subroutine
end module update_scf_mixing_mpi_interface
