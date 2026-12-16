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
        integer, intent(in) :: orbital_a
        integer, intent(in) :: orbital_b
        integer, intent(in) :: rank_cache_slot
        integer, intent(in) :: frequency_cache_slot
        integer, intent(in) :: multipole_rank

        ! Local declarations
        integer :: packed_kernel_key, cached_frequency_slot, cached_rank_slot, radial_index
        real(real64) :: photon_wave_number, epsi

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
        do radial_index = 1, radial_point_count
            call normalized_kernels(multipole_rank,photon_wave_number*radial_grid(radial_index), &
                breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index), &
                breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index))
        end do
    end subroutine build_breit_bessel_kernels

    pure subroutine normalized_kernels(order,x,phi,psi)
        use, intrinsic :: iso_fortran_env, only: real64
        integer, intent(in) :: order
        real(real64), intent(in) :: x
        real(real64), intent(out) :: phi,psi
        integer :: i
        real(real64) :: factor, previous, current, next, scale, sine, cosine

        ! Subtracting the constant term after evaluation loses precision at small x.
        if (x <= 1.0_real64) then
            phi = kernel_series(x,2*order+1)
            psi = kernel_series(x,-2*order-1)
            return
        end if
        sine = sin(x)
        cosine = cos(x)
        if (order == 0) then
            phi = sine/x-1.0_real64
            psi = cosine-1.0_real64
            return
        end if

        ! Recur on -x**(l+1)*y_l/(2*l-1)!! directly. Unlike j_l, this solution
        ! remains stable under forward recurrence when the order exceeds x.
        previous = cosine
        current = cosine+x*sine
        do i = 1,order-1
            next = current-x*x*previous/real((2*i+1)*(2*i-1),real64)
            previous = current
            current = next
        end do
        psi = current-1.0_real64
        if (x <= real(order+1,real64)) then
            phi = kernel_series(x,2*order+1)
            return
        end if

        ! Use forward recurrence for the regular solution only above the order.
        previous = sine/x
        current = (previous-cosine)/x
        scale = 3.0_real64/x
        do i = 1,order-1
            factor = real(2*i+1,real64)/x
            next = factor*current-previous
            previous = current
            current = next
            scale = scale*real(2*i+3,real64)/x
        end do
        phi = scale*current-1.0_real64
    end subroutine normalized_kernels

    pure real(real64) function kernel_series(x,offset) result(value)
        use, intrinsic :: iso_fortran_env, only: real64
        real(real64), intent(in) :: x
        integer, intent(in) :: offset
        real(real64) :: term
        integer :: i

        value = 0.0_real64
        term = 1.0_real64
        do i = 1,128
            term = -0.5_real64*x*x*term/real(i*(2*i+offset),real64)
            value = value+term
            if (abs(term) <= epsilon(value)*abs(value)) return
        end do
        error stop "Breit Bessel series did not converge"
    end function kernel_series
end module build_breit_bessel_kernels_interface
