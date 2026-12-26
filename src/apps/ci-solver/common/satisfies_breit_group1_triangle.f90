module satisfies_breit_group1_triangle_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: satisfies_breit_group1_triangle
contains

    !      Evaluate the triangular relation for the Breit integral of
    !      See paper by I. Grant and B McKenzie, JPB 13, (1980) 2671-2681
    !      formula 5
    logical function satisfies_breit_group1_triangle (orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_order)
        !  Module dependencies
        use orbital_csf_basis, only: orbital_l, orbital_two_j
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_order

        ! Local declarations
        integer :: orbital_l_a,orbital_l_b,orbital_l_c,orbital_l_d,two_j_a,two_j_b,two_j_c,two_j_d,candidate_tensor_rank

        orbital_l_a = orbital_l(orbital_a)
        orbital_l_b = orbital_l(orbital_b)
        orbital_l_c = orbital_l(orbital_c)
        orbital_l_d = orbital_l(orbital_d)
        two_j_a = orbital_two_j(orbital_a)
        two_j_b = orbital_two_j(orbital_b)
        two_j_c = orbital_two_j(orbital_c)
        two_j_d = orbital_two_j(orbital_d)

        satisfies_breit_group1_triangle = .false.

        do candidate_tensor_rank = radial_integral_order-1,radial_integral_order+1
            if ((mod(radial_integral_order+orbital_l_a+orbital_l_b,2)==1).and.(abs(two_j_a-two_j_b)<=2*candidate_tensor_rank).and. &
                (abs(two_j_a+two_j_b)>=2*candidate_tensor_rank)) then
                if ((mod(radial_integral_order+orbital_l_c+orbital_l_d,2)==1).and. &
                    (abs(two_j_c-two_j_d)<=2*candidate_tensor_rank).and. &
                    (abs(two_j_c+two_j_d)>=2*candidate_tensor_rank)) then
                    satisfies_breit_group1_triangle = .true.
                    return
                end if
            end if
        end do

        return
    end function satisfies_breit_group1_triangle
end module satisfies_breit_group1_triangle_interface
