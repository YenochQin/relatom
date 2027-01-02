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
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: orbital_index_radix, max_orbitals
        use breit_rank_offsets, only: maximum_breit_multipole_rank
        use breit_kernel_cache, only: restore_kernel, store_kernel
        use breit_bessel_workspace, only: breit_phi_minus_one, breit_psi_minus_one, breit_photon_wave_numbers
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: working_tolerance
        use radial_grid_state, only: radial_point_count, radial_grid
        use orbital_csf_basis, only: orbital_energy_parameters
        use breit_bessel_cache_keys, only: kernel_matches, publish_kernel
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

        if (multipole_rank < 0 .or. multipole_rank > maximum_breit_multipole_rank+1) error stop "Invalid Breit kernel order"
        if (min(orbital_a,orbital_b) < 1 .or. max(orbital_a,orbital_b) > max_orbitals) error stop "Invalid Breit kernel pair"
        if (min(rank_cache_slot,frequency_cache_slot) < 1 .or. max(rank_cache_slot,frequency_cache_slot) > 2) &
            error stop "Invalid Breit kernel slot"
        epsi = sqrt(0.1_real64*working_tolerance)
        ! Key the four reusable slots by order and the unordered orbital pair.
        packed_kernel_key = max(orbital_a,orbital_b) + orbital_index_radix*(min(orbital_a,orbital_b) + orbital_index_radix* &
            multipole_rank)
        if (kernel_matches(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)) return
        ! Reciprocal multiplication can cross the zero-kernel threshold and change the closed-shell shift.
        photon_wave_number = transverse_photon_frequency_scale* &
            abs(orbital_energy_parameters(orbital_a)-orbital_energy_parameters(orbital_b))/relativity%speed_of_light_au
        breit_photon_wave_numbers(frequency_cache_slot) = photon_wave_number
        do cached_frequency_slot = 1, 2
            do cached_rank_slot = 1, 2
                if (.not.kernel_matches(cached_rank_slot,cached_frequency_slot,packed_kernel_key,orbital_a,orbital_b)) cycle
                breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = &
                    breit_phi_minus_one(cached_rank_slot,cached_frequency_slot, &
                    :radial_point_count)
                breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = &
                    breit_psi_minus_one(cached_rank_slot,cached_frequency_slot, &
                    :radial_point_count)
                call publish_kernel(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)
                return
            end do
        end do
        if (photon_wave_number < epsi**2) then
            ! Normalized kernels minus one vanish in the zero-frequency limit.
            breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = 0.0_real64
            breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,:radial_point_count) = 0.0_real64
            call publish_kernel(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)
            return
        end if
        if (restore_kernel(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)) then
            call publish_kernel(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)
            return
        end if
        do radial_index = 1, radial_point_count
            call normalized_kernels(multipole_rank,photon_wave_number*radial_grid(radial_index), &
                breit_phi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index), &
                breit_psi_minus_one(rank_cache_slot,frequency_cache_slot,radial_index))
        end do
        call store_kernel(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)
        call publish_kernel(rank_cache_slot,frequency_cache_slot,packed_kernel_key,orbital_a,orbital_b)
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
