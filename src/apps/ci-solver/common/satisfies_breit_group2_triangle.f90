module satisfies_breit_group2_triangle_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: satisfies_breit_group2_triangle
contains

    !      Evaluate the triangle relations for Breit integrals of type 2
    !      See Grant and McKenzier JPB 13 (1980), 2675-2681 formula 5
    logical function satisfies_breit_group2_triangle (orbital_a,orbital_b,orbital_c,orbital_d,tensor_rank)
        !  Module dependencies
        use orbital_csf_basis, only: orbital_l, orbital_two_j
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a,orbital_b,orbital_c,orbital_d,tensor_rank

        ! Local declarations
        integer :: orbital_l_a,orbital_l_b,orbital_l_c,orbital_l_d,two_j_a,two_j_b,two_j_c,two_j_d

        orbital_l_a = orbital_l(orbital_a)
        orbital_l_b = orbital_l(orbital_b)
        orbital_l_c = orbital_l(orbital_c)
        orbital_l_d = orbital_l(orbital_d)
        two_j_a = orbital_two_j(orbital_a)
        two_j_b = orbital_two_j(orbital_b)
        two_j_c = orbital_two_j(orbital_c)
        two_j_d = orbital_two_j(orbital_d)

        satisfies_breit_group2_triangle = .false.

        if ((mod(tensor_rank+orbital_l_a+orbital_l_b,2)==0).and.(abs(two_j_a-two_j_b)<=2*tensor_rank).and.           &
            (abs(two_j_a+two_j_b)>=2*tensor_rank)) then
            if ((mod(tensor_rank+orbital_l_c+orbital_l_d,2)==0).and.(abs(two_j_c-two_j_d)<=2*tensor_rank).and.        &
                (abs(two_j_c+two_j_d)>=2*tensor_rank)) then
                satisfies_breit_group2_triangle = .true.
                return
            end if
        end if

        return
    end function satisfies_breit_group2_triangle
end module satisfies_breit_group2_triangle_interface
