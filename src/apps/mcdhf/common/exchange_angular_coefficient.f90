! Return the angular coefficient used in the exchange potential.
module exchange_angular_coefficient_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: exchange_angular_coefficient
contains

    ! Evaluate g_k for the given CSF when at least one subshell is filled.
    ! See Grant et al., Comput. Phys. Commun. 21 (1980) 207-231, Eq. (7).
    real(real64) function exchange_angular_coefficient (multipole_rank, csf_index, orbital_a, orbital_b)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_kappa, orbital_two_j
        use relativistic_three_j, only: relativistic_three_j_value
        use csf_quantum_queries, only: csf_occupation
        implicit none (type, external)

        ! Arguments
        integer  :: multipole_rank
        integer  :: csf_index
        integer , intent(in) :: orbital_a
        integer , intent(in) :: orbital_b

        ! Local declarations
        integer :: orbital_a_occupation, orbital_b_occupation
        real(real64) :: angular_factor

        orbital_a_occupation = csf_occupation (orbital_a,csf_index)
        orbital_b_occupation = csf_occupation (orbital_b,csf_index)
        if (orbital_a_occupation==orbital_two_j(orbital_a) + 1 .or. orbital_b_occupation==orbital_two_j(orbital_b)+1) then
            angular_factor = relativistic_three_j_value(orbital_kappa(orbital_a),multipole_rank,orbital_kappa(orbital_b))
            exchange_angular_coefficient = -real(orbital_a_occupation*orbital_b_occupation, kind=real64)*angular_factor* &
                angular_factor
        else
            exchange_angular_coefficient = 0.0_real64
        end if

        return
    end function exchange_angular_coefficient
end module exchange_angular_coefficient_interface
