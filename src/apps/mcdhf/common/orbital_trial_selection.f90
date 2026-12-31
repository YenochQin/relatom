! One successful update may require a second potential and a change
! of method. Do not commit the trial before the retry decision.
module orbital_trial_selection
    use iso_fortran_env, only: real64
    use scf_iteration_state, only: radial_solution_methods,orbital_updates_per_scf_iteration
    use orbital_csf_basis, only: orbital_energy_parameters
    use radial_trial_control, only: normalize_trial
    implicit none (type,external)
    private
    public :: change_method
contains
    logical function change_method(orbital_index,old_orbital_energy,radial_norm) result(retry)
        integer, intent(in) :: orbital_index
        real(real64), intent(in) :: old_orbital_energy,radial_norm
        real(real64) :: relative_energy_change,normalization_factor,normalization_error
        real(real64), parameter :: method_switch_norm_error_threshold = 2.0e-1_real64
        real(real64), parameter :: method_switch_energy_change_threshold = 5.0e-3_real64
        real(real64), parameter :: iteration_reduction_energy_threshold = 1.0e-4_real64

        retry=.false.
        call normalize_trial(radial_norm)
        ! Check if different method should be used or if improvement
        ! count should be reduced
        relative_energy_change = abs(1.0_real64 - old_orbital_energy/orbital_energy_parameters(orbital_index))
        if (radial_solution_methods(orbital_index) == 1) then
            normalization_factor = 1.0_real64/max(radial_norm,tiny(radial_norm))
            normalization_error = max(abs(1.0_real64 - radial_norm),abs(normalization_factor - 1.0_real64))
            if (relative_energy_change<method_switch_energy_change_threshold .and. &
                & normalization_error>method_switch_norm_error_threshold) then
                radial_solution_methods(orbital_index) = 2
                retry=.true.
            end if
        else
            if (relative_energy_change<iteration_reduction_energy_threshold .and. orbital_updates_per_scf_iteration>1) &
                orbital_updates_per_scf_iteration = orbital_updates_per_scf_iteration - 1
        end if
    end function
end module orbital_trial_selection
