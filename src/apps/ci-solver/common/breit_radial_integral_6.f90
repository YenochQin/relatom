! Look up or calculate a type-6 transverse Breit radial integral.
module breit_radial_integral_6_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_radial_integral_6
contains

    ! Pack the radial order and orbital quartet in base orbital_count + 1. Insert cache misses in sorted order.
    subroutine breit_radial_integral_6 (orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_order,radial_integral_value)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use breit_integral_tables, only: cached_breit_integral
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_b, orbital_c, orbital_d, radial_integral_order
        real(real64), intent(out) :: radial_integral_value

        radial_integral_value = cached_breit_integral(6,orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_order)
    end subroutine breit_radial_integral_6
end module breit_radial_integral_6_interface
