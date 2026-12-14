! Tabulate the radial Bessel kernels used in transverse Breit integrals.
module build_breit_bessel_kernels_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_breit_bessel_kernels
contains

    ! This routine evaluates the functions
    !
    !                (2K+1)!!
    !    BESSJ  =    --------  J  (w   r) - 1  =  PHI  (w   r) - 1
    !                       K   K   ab               K   ab
    !                (w   r)
    !                  ab
    ! and
    !                       K+1
    !                (w   r)
    !                  ab
    !    BESSN  =  - --------  N  (w   r) - 1  =  PSI  (w   r) - 1
    !                (2K-1)!!   K   ab               K   ab
    !
    ! where J and N ARE spherical Bessel functions, and
    !
    ! w_ab is the orbital energy difference in magnitude divided by c, scaled by transverse_photon_frequency_scale.
    !
    ! where  E(I)  is the eigenvalue for orbital  I . The writeup (B J
    ! McKenzie, I P Grant, and P H Norrington, Computer Phys Commun 21
    ! (1980) 233-246) is incorrect in its description of the output of
    ! this routine.
    !
    ! The  routine uses equations given in M Abramowitz and I A STegun
    ! to evaluate the functions. Devices are used to reduce the number
    ! of actual evaluations of these functions.
    subroutine build_breit_bessel_kernels(orbital_a, orbital_b, rank_cache_slot, frequency_cache_slot, multipole_rank)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use bessel_function_workspace, only: breit_phi_minus_one, breit_psi_minus_one, breit_photon_wave_numbers
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: working_tolerance, speed_of_light_au
        use radial_grid_state, only: radial_point_count, radial_grid
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_principal_n, orbital_symmetry_labels
        use breit_bessel_cache_keys, only: breit_bessel_kernel_keys
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        implicit none (type, external)

        ! Arguments
        integer :: factor_index, asymptotic_term_index
        real(real64) :: radial_argument
        integer, intent(in) :: orbital_a
        integer, intent(in) :: orbital_b
        integer, intent(in) :: rank_cache_slot
        integer, intent(in) :: frequency_cache_slot
        integer, intent(in) :: multipole_rank

        ! Local constants

        ! Local declarations
        integer :: packed_kernel_key, cached_frequency_slot, cached_rank_slot, series_term_index, bessel_order, radial_index, &
            asymptotic_start_index, order_modulo_four, swap_sine_and_cosine
        real(real64) :: epsi, photon_wave_number, series_factor, bessel_series_term, neumann_series_term, bessel_kernel_sum, &
            neumann_kernel_sum, dfnm, dfn, ssn, scn&
            , sine_phase_term, cosine_phase_term, inverse_radial_argument, asymptotic_coefficient, previous_sine_term

        epsi = sqrt(0.1_real64*working_tolerance)
        ! Key the four reusable slots by order and the unordered orbital pair.
        packed_kernel_key = max(orbital_a,orbital_b) + orbital_index_radix*(min(orbital_a,orbital_b) + orbital_index_radix* &
            multipole_rank)
        if (packed_kernel_key == breit_bessel_kernel_keys(rank_cache_slot,frequency_cache_slot)) return
        photon_wave_number = transverse_photon_frequency_scale* &
            abs(orbital_energy_parameters(orbital_a)-orbital_energy_parameters(orbital_b))/speed_of_light_au
        breit_photon_wave_numbers(frequency_cache_slot) = photon_wave_number
        do cached_frequency_slot = 1, 2
            do cached_rank_slot = 1, 2
                if (breit_bessel_kernel_keys(cached_rank_slot,cached_frequency_slot) /= packed_kernel_key) cycle
                breit_bessel_kernel_keys(rank_cache_slot,frequency_cache_slot) = packed_kernel_key
                if (rmcdhf_debug_flags(7)) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(93x,i2,a2,2x,i2,a2,2x,i2,2x,"(",i2,",",i2,")",2x,"(",i2,",",i2,")")') &
                        orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), orbital_principal_n(orbital_b) &
                        & , orbital_symmetry_labels(orbital_b), multipole_rank, &
                        cached_rank_slot, cached_frequency_slot, rank_cache_slot, frequency_cache_slot
                end if
                breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = &
                    breit_phi_minus_one(cached_rank_slot,cached_frequency_slot, &
                    :radial_point_count)
                breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = &
                    breit_psi_minus_one(cached_rank_slot,cached_frequency_slot, &
                    :radial_point_count)
                return
            end do
        end do
        if (rmcdhf_debug_flags(7)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(93x,i2,a2,2x,i2,a2,2x,i2,2x,"New",6x,"(",i2,",",i2,")")') &
                orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), orbital_principal_n(orbital_b), &
                & orbital_symmetry_labels(orbital_b), multipole_rank, rank_cache_slot, frequency_cache_slot
        end if
        breit_bessel_kernel_keys(rank_cache_slot,frequency_cache_slot) = packed_kernel_key
        if (photon_wave_number < epsi**2) then
            ! Normalized kernels minus one vanish in the zero-frequency limit.
            breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = 0.0_real64
            breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = 0.0_real64
            return
        end if
        bessel_order = multipole_rank
        breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,1) = 0.0_real64
        breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,1) = 0.0_real64
        ! Use a four-term power series for low w*r
        do radial_index = 2, radial_point_count
            series_factor = -0.5_real64*(radial_grid(radial_index)*photon_wave_number)**2
            bessel_series_term = 1.0_real64
            neumann_series_term = 1.0_real64
            bessel_kernel_sum = 0.0_real64
            neumann_kernel_sum = 0.0_real64
            do series_term_index = 1, 4
                bessel_series_term = bessel_series_term*series_factor/real(series_term_index* &
                    (2*(bessel_order + series_term_index) + 1), kind=real64)
                neumann_series_term = neumann_series_term*series_factor/real(series_term_index* &
                    (2*(series_term_index - bessel_order) - 1), kind=real64)
                bessel_kernel_sum = bessel_kernel_sum + bessel_series_term
                neumann_kernel_sum = neumann_kernel_sum + neumann_series_term
                if (abs(bessel_series_term)>=abs(bessel_kernel_sum)*epsi .or. &
                    abs(neumann_series_term)>=abs(neumann_kernel_sum)*epsi) &
                    cycle
                exit
            end do
            if (series_term_index > 4) exit
            breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index) = bessel_kernel_sum
            breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index) = neumann_kernel_sum
        end do
        if (radial_index > radial_point_count) return
        asymptotic_start_index = radial_index
        ! Use the sine/cosine expansion beyond the power-series region.
        if (bessel_order == 0) then
            dfnm = 1.0_real64
            dfn = 1.0_real64
        else
            dfnm = 1.0_real64
            do factor_index = 3, 2*bessel_order - 1, 2
                dfnm = dfnm*real(factor_index, kind=real64)
            end do
            dfn = dfnm*real(2*bessel_order + 1, kind=real64)
        end if
        dfnm = 1.0_real64/dfnm
        order_modulo_four = mod(bessel_order,4)
        select case (order_modulo_four)
        case (1)
            ! NN = 1, 5, 9, ...
            ssn = -1.0_real64
            scn = 1.0_real64
            swap_sine_and_cosine = 1
        case (2)
            ! N = 2, 6, 10, ....
            ssn = -1.0_real64
            scn = -1.0_real64
            swap_sine_and_cosine = 0
        case (3)
            ! NN = 3, 7, 11,...
            ssn = 1.0_real64
            scn = -1.0_real64
            swap_sine_and_cosine = 1
        case default
            ! NN = 0, 4, 8,...
            ssn = 1.0_real64
            scn = 1.0_real64
            swap_sine_and_cosine = 0
        end select
        do radial_index = asymptotic_start_index, radial_point_count
            radial_argument = photon_wave_number*radial_grid(radial_index)
            if (swap_sine_and_cosine == 0) then
                sine_phase_term = ssn*sin(radial_argument)
                cosine_phase_term = scn*cos(radial_argument)
            else
                sine_phase_term = ssn*cos(radial_argument)
                cosine_phase_term = scn*sin(radial_argument)
            end if
            inverse_radial_argument = 1.0_real64/radial_argument
            asymptotic_coefficient = inverse_radial_argument
            bessel_kernel_sum = asymptotic_coefficient*sine_phase_term
            neumann_kernel_sum = asymptotic_coefficient*cosine_phase_term
            do asymptotic_term_index = 1, bessel_order
                previous_sine_term = sine_phase_term
                sine_phase_term = cosine_phase_term
                cosine_phase_term = -previous_sine_term
                asymptotic_coefficient = asymptotic_coefficient*inverse_radial_argument* &
                    real((bessel_order + asymptotic_term_index)*(bessel_order - asymptotic_term_index + 1), kind=real64)/ &
                    real(2*asymptotic_term_index, kind=real64)
                bessel_kernel_sum = bessel_kernel_sum + asymptotic_coefficient*sine_phase_term
                neumann_kernel_sum = neumann_kernel_sum + asymptotic_coefficient*cosine_phase_term
            end do
            bessel_kernel_sum = bessel_kernel_sum*dfn/radial_argument**bessel_order - 1.0_real64
            neumann_kernel_sum = neumann_kernel_sum*radial_argument**(bessel_order + 1)*dfnm - 1.0_real64
            breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index) = bessel_kernel_sum
            breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index) = neumann_kernel_sum
        end do
        return
        return
    end subroutine build_breit_bessel_kernels
end module build_breit_bessel_kernels_interface
