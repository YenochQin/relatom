module update_scf_mixing_mpi_interface
    use iso_fortran_env, only: real64
    use eol_weights, only: normalized_eol_weights
    use orbital_csf_basis, only: orbital_count
    use atomic_calculation_state, only: selected_level_count
    use scf_iteration_state, only: level_average_weights,orbital_occupation_weights
    use scf_mixing_values, only: local_occupation,mix_energy
    use mpi_state, only: mpi_rank,mpi_process_count,mpi_allreduce,mpi_sum,mpi_double_precision,mpi_comm_world
    use mpi_io_errors, only: check_mpi_status
    implicit none (type, external)
    private
    public :: update_scf_mixing_mpi
contains
    subroutine update_scf_mixing_mpi(weighted_average_energy)
        real(real64), intent(out) :: weighted_average_energy
        integer :: orbital
        real(real64) :: local
        integer :: mpi_status
        call normalized_eol_weights(level_average_weights(:selected_level_count))
        do orbital=1,orbital_count
            local=local_occupation(orbital,mpi_rank,mpi_process_count)
            call mpi_allreduce(local,orbital_occupation_weights(orbital),1,mpi_double_precision,mpi_sum,mpi_comm_world,mpi_status)
            call check_mpi_status(mpi_status,"SCF occupation")
        end do
        call mix_energy(weighted_average_energy,mpi_rank)
    end subroutine
end module update_scf_mixing_mpi_interface
