module satisfies_coulomb_triangle_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: satisfies_coulomb_triangle
contains

    ! Require both even orbital parity and the l_a, k, l_b triangle.
    logical function satisfies_coulomb_triangle (first_orbital_l, multipole_rank, second_orbital_l)
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_orbital_l
        integer, intent(in) :: multipole_rank
        integer, intent(in) :: second_orbital_l
        if (mod(multipole_rank + first_orbital_l + second_orbital_l,2) /= 0) then
            satisfies_coulomb_triangle = .false.
        else
            if (abs(first_orbital_l - second_orbital_l) > multipole_rank) then
                satisfies_coulomb_triangle = .false.
            else if (first_orbital_l + second_orbital_l < multipole_rank) then
                satisfies_coulomb_triangle = .false.
            else
                satisfies_coulomb_triangle = .true.
            end if
        end if

        return
    end function satisfies_coulomb_triangle
end module satisfies_coulomb_triangle_interface
