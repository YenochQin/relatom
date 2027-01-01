! Form the Coulomb angular factor from two reduced spherical harmonics.
module coulomb_angular_factor
    implicit none (type, external)

    ! Module interface
    private
    public :: coulomb_angular_factor_value
contains
    subroutine coulomb_angular_factor_value(abs_kappa_a,abs_kappa_b,abs_kappa_c,abs_kappa_d,orbital_l_a,orbital_l_b,orbital_l_c, &
        orbital_l_d,multipole_rank,coulomb_angular_factor)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use numeric_constants,          only:  zero
        use angular_screening, only: small_angular_term
        use angular_triangle_and_parity, only: satisfies_angular_triangle_and_parity
        use reduced_angular_matrix_element, only: reduced_angular_element
        implicit none (type, external)

        ! Arguments
        integer, intent(in)        :: abs_kappa_a,abs_kappa_b,abs_kappa_c,abs_kappa_d,orbital_l_a,orbital_l_b, &
            orbital_l_c,orbital_l_d,multipole_rank
        real(real64), intent(out)  :: coulomb_angular_factor

        ! Local declarations
        integer :: harmonic_rank, twice_phase_exponent
        coulomb_angular_factor=zero
        ! For each density pair, apply the orbital-l triangle and even l+l'+k selection.
        if(satisfies_angular_triangle_and_parity(orbital_l_a,orbital_l_c,multipole_rank) == 0)return
        if(satisfies_angular_triangle_and_parity(orbital_l_b,orbital_l_d,multipole_rank) == 0)return
        harmonic_rank=(2*multipole_rank+1)/2
        coulomb_angular_factor=reduced_angular_element (abs_kappa_a,harmonic_rank,abs_kappa_c)
        if(small_angular_term(coulomb_angular_factor))return
        coulomb_angular_factor=coulomb_angular_factor*reduced_angular_element (abs_kappa_b,harmonic_rank,abs_kappa_d)
        if(small_angular_term(coulomb_angular_factor))return
        ! Combine the two reduced elements with the phase for this orbital ordering.
        twice_phase_exponent=orbital_l_c-2*multipole_rank-orbital_l_a+orbital_l_d-orbital_l_b
        if((twice_phase_exponent/4)*4 /= twice_phase_exponent)coulomb_angular_factor=-coulomb_angular_factor
        return
    end subroutine coulomb_angular_factor_value
end module coulomb_angular_factor
