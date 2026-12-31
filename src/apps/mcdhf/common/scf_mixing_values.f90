module scf_mixing_values
    use iso_fortran_env, only: real64
    use angular_contractions, only: begin_density_epoch
    use atomic_calculation_state, only: requested_level_indices,selected_level_count
    use scf_iteration_state, only: level_average_weights
    use eigenstate_expansions, only: shifted_eigenvalues
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block,symmetry_block_count
    use symmetry_block_offsets, only: csf_offsets_by_block
    use block_mean_energies, only: mean_energy_by_block
    use eol_level_blocks, only: level_block_indices
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    use csf_quantum_queries, only: csf_occupation
    use scf_report, only: report_mixing
    use scf_level_output, only: write_level
    implicit none (type, external)
    private
    public :: local_occupation, mix_energy
contains
    real(real64) function local_occupation(orbital,rank,ranks) result(total)
        integer, intent(in) :: orbital,rank,ranks
        integer :: block,csf
        total=0.0_real64
        do block=1,symmetry_block_count
            do csf=rank+1,csf_counts_by_block(block),ranks
                total=total+csf_density_matrix_element(.true.,csf,csf,block)*csf_occupation(orbital,csf+csf_offsets_by_block(block))
            end do
        end do
    end function

    subroutine mix_energy(average,rank)
        real(real64), intent(out) :: average
        integer, intent(in) :: rank
        real(real64) :: energy
        integer :: level,block
        average=0.0_real64
        do level=1,selected_level_count
            block=level_block_indices(level)
            energy=mean_energy_by_block(block)+shifted_eigenvalues(level)
            if (rank==0) call write_level(level,block,requested_level_indices(level),energy,level_average_weights(level))
            average=average+level_average_weights(level)*energy
        end do
        if (rank==0) call report_mixing(average)
        call begin_density_epoch()
    end subroutine
end module scf_mixing_values
