module transition_output_cutoff
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private
    public :: transition_probability_cutoff, passes_rate_cutoff

    ! Module state
    real(real64) :: transition_probability_cutoff = 0.0_real64  ! s^-1, inclusive
contains
    pure logical function passes_rate_cutoff(rate_au, initial_weight, final_weight, babushkin_rate_au)
        use atomic_calculation_state, only: einstein_a_au_to_si
        real(real64), intent(in) :: rate_au
        integer, intent(in) :: initial_weight, final_weight
        real(real64), intent(in), optional :: babushkin_rate_au
        real(real64) :: rate_scale

        ! Both electric gauges must pass. Both signed rates use the final
        ! level's statistical weight; emission uses the upper level's weight.
        rate_scale = einstein_a_au_to_si
        if (rate_au > 0.0_real64) rate_scale = rate_scale * final_weight / initial_weight
        passes_rate_cutoff = abs(rate_au) * rate_scale >= transition_probability_cutoff
        if (present(babushkin_rate_au)) then
            passes_rate_cutoff = passes_rate_cutoff .and. abs(babushkin_rate_au) * rate_scale >= transition_probability_cutoff
        end if
    end function passes_rate_cutoff
end module transition_output_cutoff
