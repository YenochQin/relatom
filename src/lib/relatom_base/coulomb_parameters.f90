! Coulomb parameters for a supplied charge, not necessarily the nuclear charge.
module coulomb_parameters
    use, intrinsic :: iso_fortran_env, only: real64
    use relativistic_parameters, only: relativistic_parameters_t
    implicit none (type, external)
    private
    public :: asymptotic_charge, nuclear_coupling, squared_nuclear_coupling, coupling_from_inverse
    public :: coulomb_exponent, orbital_origin_exponent
contains
    pure real(real64) function asymptotic_charge(z, electrons, subtract_screening) result(charge)
        real(real64), intent(in) :: z
        integer, intent(in) :: electrons
        logical, intent(in) :: subtract_screening

        ! Thomas-Fermi subtracts the screening charge. SCF adds the signed correction.
        if (subtract_screening) then
            charge = z - real(electrons - 1, real64)
        else
            charge = z + real((-electrons) + 1, real64)
        end if
    end function

    pure real(real64) function nuclear_coupling(charge, parameters) result(value)
        real(real64), intent(in) :: charge
        type(relativistic_parameters_t), intent(in) :: parameters

        value = charge/parameters%speed_of_light_au
    end function

    pure real(real64) function coupling_from_inverse(charge, inverse_c) result(value)
        real(real64), intent(in) :: charge, inverse_c

        value = charge*inverse_c
    end function

    pure real(real64) function squared_nuclear_coupling(charge, parameters) result(value)
        real(real64), intent(in) :: charge
        type(relativistic_parameters_t), intent(in) :: parameters
        real(real64) :: ratio

        ratio = nuclear_coupling(charge, parameters)
        value = ratio*ratio
    end function

    ! Energy estimates apply their own strict bound before evaluating this root.
    pure real(real64) function coulomb_exponent(kappa_squared, coupling_squared) result(value)
        real(real64), intent(in) :: kappa_squared, coupling_squared

        value = sqrt(kappa_squared - coupling_squared)
    end function

    pure subroutine orbital_origin_exponent(kappa, finite_nucleus, coupling_squared, exponent, valid)
        integer, intent(in) :: kappa
        logical, intent(in) :: finite_nucleus
        real(real64), intent(in) :: coupling_squared
        real(real64), intent(out) :: exponent
        logical, intent(out) :: valid
        real(real64) :: kappa_squared

        valid = .true.
        if (finite_nucleus) then
            exponent = real(abs(kappa), real64)
        else
            kappa_squared = real(abs(kappa)*abs(kappa), real64)
            valid = kappa_squared >= coupling_squared
            if (valid) exponent = coulomb_exponent(kappa_squared, coupling_squared)
        end if
    end subroutine
end module coulomb_parameters
