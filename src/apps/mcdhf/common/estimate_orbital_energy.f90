! Estimate the energy parameter for a radial orbital during optimization.
module estimate_orbital_energy_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_orbital_energy
contains

    !   This  subprogram implements  Part 1 of Algorithm 7.1 of C Froese
    !   Fischer, Comput Phys Rep, 3 (1986) 320-321.
    subroutine estimate_orbital_energy(orbital_index)
        ! Module dependencies
        use coulomb_parameters, only: asymptotic_charge, coupling_from_inverse, coulomb_exponent
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: electron_count, nuclear_charge
        use orbital_csf_basis, only: orbital_kappa, orbital_principal_n
        use scf_iteration_state, only: lower_trial_energy_bound, upper_trial_energy_bound, initial_lower_trial_energy_bound, &
            initial_upper_trial_energy_bound, asymptotic_nuclear_charge
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index

        ! Local declarations
        integer :: principal_n, absolute_kappa
        real(real64) :: fine_structure_constant, speed_of_light_squared, radial_quantum_number, absolute_kappa_real, &
            & kappa_squared, charge_times_fine_structure_constant, gamma, dirac_energy_over_rest_energy
        ! Initializations
        fine_structure_constant = relativity%inverse_speed_of_light_au()
        speed_of_light_squared = relativity%speed_of_light_squared()
        principal_n = orbital_principal_n(orbital_index)
        absolute_kappa = abs(orbital_kappa(orbital_index))
        radial_quantum_number = real(principal_n - absolute_kappa, kind=real64)
        absolute_kappa_real = real(absolute_kappa, kind=real64)
        kappa_squared = absolute_kappa_real*absolute_kappa_real
        ! Use the net charge seen after excluding the electron in this orbital.
        asymptotic_nuclear_charge = asymptotic_charge(nuclear_charge, electron_count, subtract_screening=.false.)
        ! Set the lower bound from the asymptotic charge.
        charge_times_fine_structure_constant = coupling_from_inverse(asymptotic_nuclear_charge, fine_structure_constant)
        if (charge_times_fine_structure_constant < absolute_kappa_real) then
            gamma = coulomb_exponent(kappa_squared, &
                charge_times_fine_structure_constant*charge_times_fine_structure_constant)
            dirac_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + (charge_times_fine_structure_constant/(gamma + &
                & radial_quantum_number + 0.5_real64))**2)
            lower_trial_energy_bound = (1.0_real64 - dirac_energy_over_rest_energy)*speed_of_light_squared
        else
            lower_trial_energy_bound = 0.25_real64*speed_of_light_squared/real(principal_n*principal_n, kind=real64)
        end if
        initial_lower_trial_energy_bound = lower_trial_energy_bound
        ! Set the upper bound from the bare nuclear charge.
        charge_times_fine_structure_constant = coupling_from_inverse(nuclear_charge, fine_structure_constant)
        if (charge_times_fine_structure_constant < absolute_kappa_real) then
            gamma = coulomb_exponent(kappa_squared, &
                charge_times_fine_structure_constant*charge_times_fine_structure_constant)
            dirac_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + (charge_times_fine_structure_constant/(gamma + &
                & radial_quantum_number - 0.5_real64))**2)
            upper_trial_energy_bound = (1.0_real64 - dirac_energy_over_rest_energy)*speed_of_light_squared
        else
            upper_trial_energy_bound = relativity%twice_speed_of_light_squared(square_first=.true.)
        end if
        initial_upper_trial_energy_bound = upper_trial_energy_bound
        return
    end subroutine estimate_orbital_energy
end module estimate_orbital_energy_interface
