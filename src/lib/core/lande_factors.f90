! Magnetic and anomalous matrix elements use the same reduced-matrix convention.
module lande_factors
    use, intrinsic :: iso_fortran_env, only: real64
    use physical_constants, only: vacuum_speed_of_light_au, electron_magnetic_anomaly
    implicit none (type, external)
    private
    public :: calculate_lande_g_factor, inverse_j_norm
contains
    pure real(real64) function inverse_j_norm(two_j_plus_one) result(norm)
        integer, intent(in) :: two_j_plus_one
        real(real64) :: electronic_j

        norm = 0.0_real64
        if (two_j_plus_one <= 1) return
        electronic_j = 0.5_real64*real(two_j_plus_one - 1, real64)
        norm = sqrt(1.0_real64/(electronic_j*(electronic_j + 1.0_real64)))
    end function

    pure subroutine calculate_lande_g_factor(two_j_plus_one, magnetic, anomalous, g, correction, total)
        integer, intent(in) :: two_j_plus_one
        real(real64), intent(in) :: magnetic, anomalous
        real(real64), intent(out) :: g, correction, total
        real(real64) :: norm

        norm = inverse_j_norm(two_j_plus_one)
        g = vacuum_speed_of_light_au*norm*magnetic
        correction = electron_magnetic_anomaly*norm*anomalous
        total = g + correction
    end subroutine
end module lande_factors
