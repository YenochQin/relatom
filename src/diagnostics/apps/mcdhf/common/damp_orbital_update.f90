module damp_orbital_update_interface
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use atomic_calculation_state, only: working_tolerance
    use radial_status, only: radial_issue
    use radial_wavefunctions, only: orbitals=>current_radial_orbitals
    use orbital_mixture, only: mix_trial,normalize_mixture,accept_trial
    implicit none (type, external)
    private
    public :: damp_orbital_update
contains
    ! Use the supplied damping factor as the weight of the old orbital.
    ! Keep the old radial components and last index in the trial workspace after the update.
    subroutine damp_orbital_update(orbital_index, orbital_sign_reversal_count, orbital_damping_factor, issue, recording)
        integer, intent(in) :: orbital_index
        integer, intent(inout) :: orbital_sign_reversal_count
        logical, optional, intent(in) :: recording
        real(real64), intent(in) :: orbital_damping_factor

        type(radial_issue), intent(out) :: issue
        real(real64) :: damping_threshold, normalization_factor

        if (.not.ieee_is_finite(orbital_damping_factor)) then
            issue = radial_issue("damping","nonfinite_weight",orbital=orbital_index)
            return
        end if
        damping_threshold = 0.01_real64*working_tolerance
        if (present(recording)) then
            if (recording) write(*,'(a,i0,a,l1,2(a,es25.17e3))') "SCF mix index=",orbital_index, &
                " applied=",orbital_damping_factor>damping_threshold," threshold=",damping_threshold, &
                " applied_weight=",merge(orbital_damping_factor,0.0_real64,orbital_damping_factor>damping_threshold)
        end if
        ! The damped branch mixes and renormalizes the spinor. The other branch takes the trial spinor directly.
        if (orbital_damping_factor > damping_threshold) then
            call mix_trial(orbital_index,orbital_sign_reversal_count,orbital_damping_factor,normalization_factor,issue)
            if (issue%stage/="") return
            if (present(recording)) then
                if (recording) write(*,'(2(a,i0),a,es25.17e3)') "SCF mixed index=",orbital_index, &
                    " before_trim=",orbitals%last_grid_index(orbital_index)," renormalize=",normalization_factor
            end if
            call normalize_mixture(orbital_index,normalization_factor,damping_threshold,issue)
            if (issue%stage/="") return
        else
            call accept_trial(orbital_index)
        end if
        if (.not.ieee_is_finite(orbitals%origin_parameters(orbital_index))) &
            issue = radial_issue("damping","nonfinite_origin",orbital=orbital_index)
    end subroutine damp_orbital_update
end module damp_orbital_update_interface
