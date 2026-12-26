! Measure the change of a radial orbital between SCF iterations.
module evaluate_radial_self_consistency_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_radial_self_consistency
contains

    ! Take the largest absolute P difference plus absolute Q difference on the common support.
    ! Scale that maximum by the square root of the orbital occupation.
    subroutine evaluate_radial_self_consistency(orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_small_component
        use scf_iteration_state, only: orbital_occupation_weights, orbital_self_consistency_errors
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index

        ! Local declarations
        integer :: common_last_grid_index, radial_index
        real(real64) :: maximum_component_difference, component_difference

        maximum_component_difference = 0.0_real64
        common_last_grid_index = min(trial_orbital_last_grid_index,orbitals%last_grid_index(orbital_index))
        do radial_index = 1, common_last_grid_index
            component_difference = &
                abs(trial_large_component(radial_index)-orbitals%large_components(radial_index,orbital_index)) + &
                & abs(trial_small_component(radial_index)-orbitals%small_components(radial_index,orbital_index))
            maximum_component_difference = max(component_difference,maximum_component_difference)
        end do
        orbital_self_consistency_errors(orbital_index) = maximum_component_difference* &
            sqrt(orbital_occupation_weights(orbital_index))
        return
    end subroutine evaluate_radial_self_consistency
end module evaluate_radial_self_consistency_interface
