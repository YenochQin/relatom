module calculate_lagrange_multipliers_interface
    use iso_fortran_env, only: real64
    use grasp_parameters, only: orbital_index_radix
    use scf_report, only: report_constraints, report_pair
    use scf_multiplier_pairs, only: initialize_multiplier_pairs
    use orbital_multiplier_fields, only: orbital_field, multiplier_value
    use orbital_lagrange_multipliers, only: lagrange_multiplier_values,lagrange_orbital_pair_labels,lagrange_multiplier_count
    use orbital_potential_coefficients, only: assemble_orbital_potential_coefficients
    use build_direct_radial_potential_interface, only: build_direct_radial_potential
    use build_exchange_radial_potential_interface, only: build_exchange_radial_potential
    use apply_off_diagonal_integrals_interface, only: apply_off_diagonal_integrals
    use iso_fortran_env, only: int64
    use radial_grid_state, only: radial_point_count
    use angular_verification, only: log_bits,log_radial_grid,verification_enabled
    implicit none (type, external)
    private
    public :: calculate_lagrange_multipliers
contains
    subroutine calculate_lagrange_multipliers(extended_optimal_level)
        logical :: extended_optimal_level
        integer :: i,a,b
        type(orbital_field) :: left,right
        real(real64) :: value
        call initialize_multiplier_pairs(0)
        if (lagrange_multiplier_count==0) return
        call report_constraints()
        do i=1,lagrange_multiplier_count
            b=lagrange_orbital_pair_labels(i)/orbital_index_radix
            a=lagrange_orbital_pair_labels(i)-orbital_index_radix*b
            call load_field(left,a,extended_optimal_level)
            call load_field(right,b,extended_optimal_level)
            value=multiplier_value(left,right,1)
            lagrange_multiplier_values(i)=value
            if (verification_enabled) call log_bits("multiplier",a,0,b,int(i,int64),lagrange_multiplier_values(i))
            call report_pair(a,b,lagrange_multiplier_values(i))
        end do
    end subroutine

    subroutine load_field(field,orbital,eol)
        type(orbital_field), intent(inout) :: field
        integer, intent(in) :: orbital
        logical, intent(in) :: eol
        if (orbital==field%orbital) return
        call assemble_orbital_potential_coefficients(eol,orbital)
        call build_direct_radial_potential(orbital)
        call build_exchange_radial_potential(orbital)
        call apply_off_diagonal_integrals()
        call log_radial_grid("multiplier_radial",orbital,radial_point_count)
        call field%store(orbital)
    end subroutine
end module calculate_lagrange_multipliers_interface
