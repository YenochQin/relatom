! Tabulate the Thomas–Fermi potential for initial orbital estimates.
module thomas_fermi_screening
    implicit none (type, external)

    ! Module interface
    private
    public :: tabulate_potential
contains

    subroutine tabulate_potential
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use coulomb_parameters, only: asymptotic_charge
        use atomic_calculation_state, only: nuclear_charge, electron_count
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_potential_state, only: negative_radius_times_potential
        use radial_potential, only: orbital_y_potential
        implicit none (type, external)

        ! Local declarations
        integer :: radial_index
        real(real64) :: screening_electron_count
        real(real64) :: one_third, residual_charge, inverse_screening_length, sqrt_scaled_radius, screening_numerator, &
            & screening_denominator, screening_amplitude

        one_third = 1.0_real64/3.0_real64
        residual_charge = asymptotic_charge(nuclear_charge, electron_count, subtract_screening=.true.)
        screening_electron_count = max(nuclear_charge - residual_charge,0.0_real64)
        inverse_screening_length = screening_electron_count**one_third/0.8853_real64
        do radial_index = 1, radial_point_count
            ! Interpolate -r*V between the nuclear potential and residual charge with the squared screening amplitude.
            sqrt_scaled_radius = sqrt(inverse_screening_length*radial_grid(radial_index))
            screening_numerator = sqrt_scaled_radius*(0.60112_real64*sqrt_scaled_radius + 1.81061_real64) + 1.0_real64
            screening_denominator = sqrt_scaled_radius*(sqrt_scaled_radius*(sqrt_scaled_radius*(sqrt_scaled_radius* &
                & (0.04793_real64*sqrt_scaled_radius + 0.21465_real64) + 0.77112_real64) + &
                1.39515_real64) + 1.81061_real64) + 1.0_real64
            screening_amplitude = screening_numerator/screening_denominator
            orbital_y_potential(radial_index) = (negative_radius_times_potential(radial_index)-residual_charge)* &
                & screening_amplitude*screening_amplitude + residual_charge
        end do

    end subroutine tabulate_potential
end module thomas_fermi_screening
