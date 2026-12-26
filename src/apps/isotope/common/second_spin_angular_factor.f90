! Evaluate the second spin-angular factor for a relativistic mass-shift integral.
module second_spin_angular_factor_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: second_spin_angular_factor
contains

    ! Evaluate the reduced sigma^(2) matrix element between -kappa_a and kappa_b in the selected convention.
    subroutine second_spin_angular_factor (spin_matrix_element_convention,bra_orbital_index,ket_orbital_index,spin_angular_factor)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_kappa
        use racah_coefficients, only: evaluate_racah_coefficient
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: spin_matrix_element_convention, bra_orbital_index, ket_orbital_index
        real(real64), intent(out) :: spin_angular_factor

        ! Local declarations
        integer :: bra_large_l, ket_large_l, bra_kappa, ket_kappa, bra_two_j, ket_two_j, ket_small_l
        real(real64) :: racah_coefficient
        bra_kappa = orbital_kappa(bra_orbital_index)
        ket_kappa = orbital_kappa(ket_orbital_index)
        ! Determine the l quantum numbers
        if (bra_kappa > 0) then
            bra_large_l =  bra_kappa
        else
            bra_large_l = -bra_kappa-1
        end if
        if (ket_kappa > 0) then
            ket_large_l =  ket_kappa
        else
            ket_large_l = -ket_kappa-1
        end if
        ! Determine the j quantum numbers and l_2 tilda
        bra_two_j = iabs(orbital_kappa(bra_orbital_index))*2-1
        ket_two_j = iabs(orbital_kappa(ket_orbital_index))*2-1
        ket_small_l = ket_two_j - ket_large_l
        if (ket_small_l == bra_large_l) then
            ! Determine the Racah W coefficients.
            call evaluate_racah_coefficient (1,bra_two_j,1,ket_two_j,2*bra_large_l,2,racah_coefficient)
            if (mod(1+bra_two_j+1+ket_two_j,4) == 0) racah_coefficient=-racah_coefficient
            spin_angular_factor =  racah_coefficient*sqrt(6.0_real64*(ket_two_j+1))
        else
            spin_angular_factor = 0.0_real64
        end if
        ! Determine the phase factor.
        if(mod(2*bra_large_l+1+bra_two_j+2,4) == 0) spin_angular_factor=-spin_angular_factor
        if(spin_matrix_element_convention == 2) then
            spin_angular_factor = sqrt(real(bra_two_j+1, kind=real64))*spin_angular_factor
        end if
        return
    end subroutine second_spin_angular_factor
end module second_spin_angular_factor_interface
