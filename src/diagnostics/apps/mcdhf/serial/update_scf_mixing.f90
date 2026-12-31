module update_scf_mixing_interface
    use iso_fortran_env, only: real64
    use eol_weights, only: normalized_eol_weights
    use orbital_csf_basis, only: orbital_count
    use atomic_calculation_state, only: selected_level_count
    use scf_iteration_state, only: level_average_weights,orbital_occupation_weights
    use scf_mixing_values, only: local_occupation,mix_energy
    use scf_detail, only: detailed_scf
    use scf_report, only: report_details
    implicit none (type, external)
    private
    public :: update_scf_mixing
contains
    subroutine update_scf_mixing(weighted_average_energy)
        real(real64), intent(out) :: weighted_average_energy
        integer :: orbital
        call normalized_eol_weights(level_average_weights(:selected_level_count))
        do orbital=1,orbital_count
            orbital_occupation_weights(orbital)=local_occupation(orbital,0,1)
        end do
        call mix_energy(weighted_average_energy,0)
        if (detailed_scf) call report_details()
    end subroutine
end module update_scf_mixing_interface
