module orbital_mixture
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_status, only: radial_issue, positive_finite
    use grasp_parameters,    only: max_radial_points
    use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, &
        trial_large_origin_parameter, trial_small_component
    use orbital_inversion_flags, only: suppress_radial_inversion
    use radial_wavefunctions, only: orbitals => current_radial_orbitals
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap
    use radial_node_count, only: count_radial_nodes
    implicit none (type, external)
    private
    public :: mix_trial, normalize_mixture, accept_trial
contains
    subroutine mix_trial(orbital_index,orbital_sign_reversal_count,orbital_damping_factor,normalization_factor,issue)
        integer, intent(in) :: orbital_index
        integer, intent(inout) :: orbital_sign_reversal_count
        real(real64), intent(in) :: orbital_damping_factor
        real(real64), intent(out) :: normalization_factor
        type(radial_issue), intent(out) :: issue
        integer :: old_last_grid_index, trial_last_grid_index, common_last_grid_index, radial_index, radial_node_count
        real(real64) :: trial_weight, old_large_component, old_small_component, original_norm_squared, first_extremum_sign
        logical :: allow_sign_reversal
        allow_sign_reversal = .not.suppress_radial_inversion(orbital_index)
        trial_weight = 1.0_real64 - orbital_damping_factor
        orbitals%origin_parameters(orbital_index) = trial_weight*trial_large_origin_parameter + orbital_damping_factor* &
            orbitals%origin_parameters(orbital_index)
        old_last_grid_index = orbitals%last_grid_index(orbital_index)
        trial_last_grid_index = trial_orbital_last_grid_index
        trial_orbital_last_grid_index = old_last_grid_index
        common_last_grid_index = max(trial_last_grid_index,old_last_grid_index)
        do radial_index = 1, common_last_grid_index
            old_large_component = orbitals%large_components(radial_index,orbital_index)
            orbitals%large_components(radial_index,orbital_index) = trial_weight*trial_large_component(radial_index) + &
                & orbital_damping_factor* &
                orbitals%large_components(radial_index, &
                & orbital_index)
            trial_large_component(radial_index) = old_large_component
            old_small_component = orbitals%small_components(radial_index,orbital_index)
            orbitals%small_components(radial_index,orbital_index) = trial_weight*trial_small_component(radial_index) + &
                & orbital_damping_factor* &
                orbitals%small_components(radial_index, &
                & orbital_index)
            trial_small_component(radial_index) = old_small_component
        end do
        ! Compute normalization factor
        orbitals%last_grid_index(orbital_index) = common_last_grid_index
        original_norm_squared = integrate_weighted_radial_overlap(orbital_index,orbital_index,0)
        if (.not.positive_finite(original_norm_squared,epsilon(1.0_real64))) then
            issue = radial_issue("damping","cancelled_norm",orbital=orbital_index)
            return
        end if
        normalization_factor = 1.0_real64/sqrt(original_norm_squared)
        ! Determine if inversion is necessary
        if (allow_sign_reversal) then
            call count_radial_nodes (orbitals%large_components(:max_radial_points,orbital_index), common_last_grid_index, &
                & radial_node_count, first_extremum_sign)
            if (first_extremum_sign < 0.0_real64) then
                orbital_sign_reversal_count = orbital_sign_reversal_count + 1
                normalization_factor = -normalization_factor
            end if
        end if
    end subroutine

    subroutine normalize_mixture(orbital_index,normalization_factor,damping_threshold,issue)
        integer, intent(in) :: orbital_index
        real(real64), intent(in) :: normalization_factor,damping_threshold
        type(radial_issue), intent(out) :: issue
        integer :: common_last_grid_index,last_radial_index
        common_last_grid_index=orbitals%last_grid_index(orbital_index)
        orbitals%origin_parameters(orbital_index) = orbitals%origin_parameters(orbital_index)*normalization_factor
        orbitals%large_components(:common_last_grid_index,orbital_index) = normalization_factor* &
            & orbitals%large_components(:common_last_grid_index,orbital_index)
        orbitals%small_components(:common_last_grid_index,orbital_index) = normalization_factor* &
            & orbitals%small_components(:common_last_grid_index,orbital_index)
        ! Trim the damped tail using the large-component threshold.
        last_radial_index = common_last_grid_index + 1
        do while (last_radial_index > 1)
            last_radial_index = last_radial_index - 1
            if (abs(orbitals%large_components(last_radial_index,orbital_index)) < damping_threshold) then
                orbitals%large_components(last_radial_index,orbital_index) = 0.0_real64
                orbitals%small_components(last_radial_index,orbital_index) = 0.0_real64
            else
                orbitals%last_grid_index(orbital_index) = last_radial_index
                exit
            end if
        end do
        if (last_radial_index <= 1) then
            issue = radial_issue("damping","empty_tail",orbital=orbital_index)
            return
        end if
    end subroutine

    subroutine accept_trial(orbital_index)
        integer, intent(in) :: orbital_index
        integer :: old_last_grid_index, trial_last_grid_index, common_last_grid_index,radial_index
        real(real64) :: old_large_component, old_small_component
        orbitals%origin_parameters(orbital_index) = trial_large_origin_parameter
        old_last_grid_index = orbitals%last_grid_index(orbital_index)
        trial_last_grid_index = trial_orbital_last_grid_index
        trial_orbital_last_grid_index = old_last_grid_index
        common_last_grid_index = max(trial_last_grid_index,old_last_grid_index)
        do radial_index = 1, common_last_grid_index
            old_large_component = orbitals%large_components(radial_index,orbital_index)
            orbitals%large_components(radial_index,orbital_index) = trial_large_component(radial_index)
            trial_large_component(radial_index) = old_large_component
            old_small_component = orbitals%small_components(radial_index,orbital_index)
            orbitals%small_components(radial_index,orbital_index) = trial_small_component(radial_index)
            trial_small_component(radial_index) = old_small_component
        end do
        orbitals%last_grid_index(orbital_index) = common_last_grid_index
    end subroutine
end module orbital_mixture
