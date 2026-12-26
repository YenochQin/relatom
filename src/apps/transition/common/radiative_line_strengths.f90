! Radiative properties of one nondegenerate level pair, in emission order.
module radiative_line_strengths
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: radiative_line, gauge_strengths, calculate_radiative_line

    type :: gauge_strengths
        real(real64) :: rate, gf, strength, amplitude
    end type

    type :: radiative_line
        logical :: electric, initial_upper, passes_cutoff
        real(real64) :: wavenumber, vacuum_wavelength
        type(gauge_strengths) :: primary, babushkin
    end type
contains
    function calculate_radiative_line(initial_level_index, final_level_index, frequency, wavenumber_per_hartree, amplitude, &
        babushkin_amplitude) result(line)
        use atomic_calculation_state, only: einstein_a_au_to_si, vacuum_speed_of_light_au
        use level_symmetry_metadata, only: initial_level_two_j_plus_one, final_level_two_j_plus_one
        use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type
        use transition_output_cutoff, only: passes_rate_cutoff
        integer, intent(in) :: initial_level_index, final_level_index
        real(real64), intent(in) :: frequency, wavenumber_per_hartree, amplitude, babushkin_amplitude
        type(radiative_line) :: line
        real(real64), parameter :: double_factorial(10) = [3.0_real64, 15.0_real64, 105.0_real64, 945.0_real64, &
            10395.0_real64, 135135.0_real64, 2027025.0_real64, 34459425.0_real64, 654729075.0_real64, 13749310575.0_real64]
        integer :: multipole_rank, initial_weight, final_weight
        real(real64) :: weight_factor, omega_over_c, rate_factor, gf_factor, strength_factor, primary_au, babushkin_au

        multipole_rank = transition_multipole_rank
        ! Statistical weights are 2J+1. The signed frequency identifies which input side is upper.
        initial_weight = initial_level_two_j_plus_one(initial_level_index)
        final_weight = final_level_two_j_plus_one(final_level_index)
        line%electric = transition_multipole_type == 0
        line%initial_upper = frequency > 0.0_real64
        line%wavenumber = abs(frequency) * wavenumber_per_hartree
        line%vacuum_wavelength = 1.0e8_real64 / line%wavenumber
        weight_factor = real(initial_weight, real64) / (2*multipole_rank + 1)
        omega_over_c = frequency / vacuum_speed_of_light_au
        rate_factor = 2.0_real64 * omega_over_c * weight_factor / final_weight
        gf_factor = vacuum_speed_of_light_au * weight_factor / omega_over_c
        strength_factor = vacuum_speed_of_light_au**(2*multipole_rank - 2) * multipole_rank * double_factorial(multipole_rank) &
            **2 / &
            ((2.0_real64*multipole_rank + 1.0_real64) * (multipole_rank + 1.0_real64) * abs(frequency)**(2*multipole_rank - 1))

        ! The primary slot holds Coulomb for electric lines and the magnetic result otherwise.
        call calculate_gauge(amplitude, line%primary, primary_au)
        if (line%electric) then
            call calculate_gauge(babushkin_amplitude, line%babushkin, babushkin_au)
            line%passes_cutoff = passes_rate_cutoff(primary_au, initial_weight, final_weight, babushkin_au)
        else
            line%passes_cutoff = passes_rate_cutoff(primary_au, initial_weight, final_weight)
        end if
    contains
        subroutine calculate_gauge(matrix_amplitude, gauge, rate_au)
            real(real64), intent(in) :: matrix_amplitude
            type(gauge_strengths), intent(out) :: gauge
            real(real64), intent(out) :: rate_au
            real(real64) :: squared_amplitude

            gauge%amplitude = matrix_amplitude
            squared_amplitude = matrix_amplitude**2
            rate_au = squared_amplitude * rate_factor
            gauge%rate = rate_au * einstein_a_au_to_si
            gauge%gf = squared_amplitude * gf_factor
            gauge%strength = gauge%gf * strength_factor
            if (.not. line%electric) then
                gauge%strength = gauge%strength * vacuum_speed_of_light_au * vacuum_speed_of_light_au * 4
            end if
            ! Report the emission rate using the upper level's weight. Keep the amplitude for phase output.
            if (line%initial_upper) then
                gauge%rate = gauge%rate * final_weight / initial_weight
            else
                gauge%rate = -gauge%rate
                gauge%gf = -gauge%gf
                gauge%strength = -gauge%strength
            end if
        end subroutine calculate_gauge
    end function calculate_radiative_line
end module radiative_line_strengths
