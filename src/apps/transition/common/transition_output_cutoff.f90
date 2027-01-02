module transition_output_cutoff
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use atomic_unit_conversions, only: einstein_a_au_to_si
    implicit none (type, external)

    ! Module interface
    private
    public :: transition_probability_cutoff, passes_rate_cutoff, passes_scaled_rate_cutoff

    ! Module state
    real(real64) :: transition_probability_cutoff = 0.0_real64  ! s^-1, inclusive
contains
    pure logical function passes_rate_cutoff(rate_au, initial_weight, final_weight, babushkin_rate_au)
        real(real64), intent(in) :: rate_au
        integer, intent(in) :: initial_weight, final_weight
        real(real64), intent(in), optional :: babushkin_rate_au

        passes_rate_cutoff = passes_scaled_rate_cutoff(einstein_a_au_to_si, transition_probability_cutoff, &
            rate_au, initial_weight, final_weight, babushkin_rate_au)
    end function passes_rate_cutoff

    pure logical function passes_scaled_rate_cutoff(scale, cutoff, rate_au, initial_weight, final_weight, &
        babushkin_rate_au) result(passes)
        real(real64), intent(in) :: scale, cutoff
        real(real64), intent(in) :: rate_au
        integer, intent(in) :: initial_weight, final_weight
        real(real64), intent(in), optional :: babushkin_rate_au
        real(real64) :: rate_scale

        ! Both electric gauges must pass. Both signed rates use the final
        ! level's statistical weight; emission uses the upper level's weight.
        rate_scale = scale
        if (rate_au > 0.0_real64) rate_scale = rate_scale * final_weight / initial_weight
        passes = abs(rate_au) * rate_scale >= cutoff
        if (present(babushkin_rate_au)) then
            passes = passes .and. abs(babushkin_rate_au) * rate_scale >= cutoff
        end if
    end function passes_scaled_rate_cutoff
end module transition_output_cutoff
