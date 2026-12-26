! Return the angular coefficient used in the direct orbital potential.
module direct_angular_coefficient_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: direct_angular_coefficient
contains

    ! Evaluate f_k for the given CSF and orbital pair using the occupations in the loaded basis.
    ! See Grant et al., Comput. Phys. Commun. 21 (1980) 207-231, Eq. (6).
    real(real64) function direct_angular_coefficient (multipole_rank, csf_index, orbital_a, orbital_b)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_kappa, orbital_two_j
        use relativistic_three_j, only: relativistic_three_j_value
        use csf_quantum_queries, only: csf_occupation
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: multipole_rank
        integer  :: csf_index
        integer , intent(in) :: orbital_a
        integer , intent(in) :: orbital_b

        ! Local declarations
        integer :: orbital_a_occupation, orbital_b_occupation, kappa
        real(real64) :: angular_factor

        if (orbital_a == orbital_b) then
            orbital_a_occupation = csf_occupation (orbital_a,csf_index)
            if (multipole_rank == 0) then
                direct_angular_coefficient = real((orbital_a_occupation*(orbital_a_occupation - 1))/2, kind=real64)
            else
                orbital_b_occupation = orbital_two_j(orbital_a) + 1
                if (orbital_a_occupation == orbital_b_occupation) then
                    kappa = orbital_kappa(orbital_a)
                    angular_factor = relativistic_three_j_value(kappa,multipole_rank,kappa)*real(orbital_a_occupation, kind=real64)
                    direct_angular_coefficient = -0.5_real64*angular_factor*angular_factor
                else
                    direct_angular_coefficient = 0.0_real64
                end if
            end if
        else
            if (multipole_rank == 0) then
                direct_angular_coefficient = real(csf_occupation (orbital_a,csf_index)*csf_occupation (orbital_b,csf_index), &
                    kind=real64)
            else
                direct_angular_coefficient = 0.0_real64
            end if
        end if
        return
    end function direct_angular_coefficient
end module direct_angular_coefficient_interface
