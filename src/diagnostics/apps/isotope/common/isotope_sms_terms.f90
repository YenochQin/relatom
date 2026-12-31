module isotope_sms_terms
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use debug_output_settings, only: angular_debug_flags, angular_debug_unit, ensure_debug_output
    use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
    use sms_contraction, only: sms_pair_weights, contract_sms_term
    implicit none (type, external)
    private
    public :: accumulate_term
contains
    subroutine accumulate_term(pair,column_csf_index,row_csf_index,angular_coefficient, &
        orbital_a,orbital_b,orbital_c,orbital_d,vinti,corrected)
        type(sms_pair_weights), intent(inout) :: pair
        integer, intent(in) :: column_csf_index,row_csf_index,orbital_a,orbital_b,orbital_c,orbital_d
        real(real64), intent(in) :: angular_coefficient
        real(real64), intent(in) :: vinti(max_orbitals,max_orbitals),corrected(max_orbitals,max_orbitals)
        integer, parameter :: tensor_rank=1

        if (angular_debug_flags(2)) then
            call ensure_debug_output()
            write (angular_debug_unit, &
                & '(" V^[(",1i2,")]_[",1i3,",",1i3,"]"," (",1i2,1a2,",",1i2,1a2,";",1i2,1a2,",",1i2,&
                &1a2,") = ",es20.12e3)') tensor_rank,column_csf_index,row_csf_index, &
                orbital_principal_n(orbital_a),orbital_symmetry_labels(orbital_a), &
                    & orbital_principal_n(orbital_b), &
                & orbital_symmetry_labels(orbital_b),                   &
                orbital_principal_n(orbital_c),orbital_symmetry_labels(orbital_c), &
                    & orbital_principal_n(orbital_d), &
                & orbital_symmetry_labels(orbital_d),angular_coefficient
        end if
        call contract_sms_term(pair,column_csf_index,row_csf_index,angular_coefficient, &
            orbital_a,orbital_b,orbital_c,orbital_d,vinti,corrected)
    end subroutine
end module isotope_sms_terms
