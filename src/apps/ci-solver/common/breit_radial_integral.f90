! Evaluate an individual radial integral for the transverse Breit interaction.
module breit_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_radial_integral
contains

    !   This routine evaluates the transverse interaction integrals:
    !
    !      ITYPE = 1: General R (k; a c | b d )
    !            = 2: General S (k; a c | b d )
    !            = 3: R (k; a , b d )
    !            = 4: F (k; a , b )
    !            = 5: G (k; a , b ) type integral
    !            = 6: H (k; a , b ) type integral
    real(real64) function breit_radial_integral (integral_type, orbital_a, orbital_c, orbital_b, orbital_d, radial_integral_rank)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use numeric_constants, only: half, two
        use radial_wavefunctions, only: orbitals => current_radial_orbitals

        ! Procedure interfaces
        use coulomb_radial_integral_interface, only: coulomb_radial_integral
        use transverse_radial_integral_interface, only: transverse_radial_integral
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: integral_type
        integer, intent(in) :: orbital_a
        integer, intent(in) :: orbital_c
        integer, intent(in) :: orbital_b
        integer, intent(in) :: orbital_d
        integer  :: radial_integral_rank

        ! Local declarations
        integer :: ac_last_grid_index, radial_index, bd_last_grid_index
        logical :: paired_orbitals, exchanged_orbitals
        real(real64) :: ac_radial_product(max_radial_points), bd_radial_product(max_radial_points)

        ac_last_grid_index = min(orbitals%last_grid_index(orbital_a),orbitals%last_grid_index(orbital_c))
        do radial_index = 1, ac_last_grid_index
            ac_radial_product(radial_index) = orbitals%large_components(radial_index, &
                & orbital_a)*orbitals%small_components(radial_index,orbital_c)
        end do
        bd_last_grid_index = min(orbitals%last_grid_index(orbital_b),orbitals%last_grid_index(orbital_d))
        do radial_index = 1, bd_last_grid_index
            bd_radial_product(radial_index) = orbitals%large_components(radial_index, &
                & orbital_b)*orbitals%small_components(radial_index,orbital_d)
        end do
        paired_orbitals = orbital_a == orbital_b .and. orbital_c == orbital_d
        exchanged_orbitals = orbital_a == orbital_d .and. orbital_c == orbital_b
        select case (integral_type)
        case (2)
            if (paired_orbitals .or. exchanged_orbitals) then
                breit_radial_integral = transverse_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                    & orbital_b,orbital_d, &
                    radial_integral_rank,1)
            else
                breit_radial_integral = (transverse_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                    & orbital_b,orbital_d, &
                    radial_integral_rank, &
                    & 1) + transverse_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product,orbital_b, &
                    & orbital_d,radial_integral_rank,2))*&
                    half
            end if
        case (3)
            if (orbital_a == orbital_c) then
                do radial_index = 1, bd_last_grid_index
                    bd_radial_product(radial_index) = bd_radial_product(radial_index) + &
                        & orbitals%large_components(radial_index,orbital_d)* &
                        orbitals%small_components(radial_index,orbital_b)
                end do
                breit_radial_integral = (coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                    & orbital_b,orbital_d, &
                    radial_integral_rank, &
                    & 0) + coulomb_radial_integral(bd_radial_product,orbital_b,orbital_d,ac_radial_product,orbital_a, &
                    & orbital_c,radial_integral_rank,0&
                    ) + coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product,orbital_b,orbital_d, &
                        & radial_integral_rank,2) + &
                    & coulomb_radial_integral(bd_radial_product, &
                    & orbital_b,orbital_d,ac_radial_product,orbital_a, &
                    & orbital_c,radial_integral_rank,2)&
                    )*half
                return
            end if
            do radial_index = 1, ac_last_grid_index
                ac_radial_product(radial_index) = ac_radial_product(radial_index) + orbitals%large_components(radial_index, &
                    & orbital_c)* &
                    orbitals%small_components(radial_index,orbital_a)
            end do
            breit_radial_integral = (coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                & orbital_b,orbital_d,radial_integral_rank, &
                & 1) + coulomb_radial_integral(bd_radial_product,orbital_b,orbital_d,ac_radial_product,orbital_a, &
                & orbital_c,radial_integral_rank,1)&
                + coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product,orbital_b,orbital_d, &
                    & radial_integral_rank, &
                    0) + coulomb_radial_integral(bd_radial_product, &
                & orbital_b,orbital_d,ac_radial_product,orbital_a,orbital_c, &
                & radial_integral_rank,0))*&
                half

        case (4)
            breit_radial_integral = coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                & orbital_b,orbital_d,radial_integral_rank, &
                & 0) + coulomb_radial_integral(bd_radial_product,orbital_b,orbital_d,ac_radial_product,orbital_a,orbital_c, &
                    & radial_integral_rank,0)
        case (6)
            breit_radial_integral = transverse_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                & orbital_b,orbital_d, &
                radial_integral_rank,1)
        case default
            ! Type 1, type 5 and the legacy fallthrough for other values.
            if (integral_type == 5) then
                paired_orbitals = .not. exchanged_orbitals
            end if
            if (paired_orbitals) then
                breit_radial_integral = two*coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                    & orbital_b,orbital_d, &
                    radial_integral_rank,1)
            else if (exchanged_orbitals) then
                breit_radial_integral = coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                    & orbital_b,orbital_d, &
                    radial_integral_rank, &
                    & 1) + coulomb_radial_integral(bd_radial_product,orbital_b,orbital_d,ac_radial_product,orbital_a, &
                        & orbital_c,radial_integral_rank,1)
            else
                breit_radial_integral = (coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product, &
                    & orbital_b,orbital_d, &
                    radial_integral_rank, &
                    & 1) + coulomb_radial_integral(ac_radial_product,orbital_a,orbital_c,bd_radial_product,orbital_b, &
                    & orbital_d,radial_integral_rank,2)&
                    + coulomb_radial_integral(bd_radial_product,orbital_b,orbital_d,ac_radial_product,orbital_a,orbital_c, &
                        & radial_integral_rank, &
                        1) + coulomb_radial_integral(bd_radial_product, &
                    & orbital_b,orbital_d,ac_radial_product,orbital_a,orbital_c, &
                    & radial_integral_rank,2))*&
                    half
            end if
        end select
    end function breit_radial_integral
end module breit_radial_integral_interface
