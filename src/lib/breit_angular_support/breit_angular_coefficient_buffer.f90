module breit_angular_coefficient_buffer
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: collect_breit_angular_coefficient, store_breit_angular_coefficient, trace_breit_angular_coefficient

    ! The application can supply its own external collector when linking.
    interface
        subroutine collect_breit_angular_coefficient(bra_csf_index, ket_csf_index, radial_integral_order, &
            bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code, coefficient)
            import real64
            implicit none (type, external)
            integer, intent(in) :: bra_csf_index, ket_csf_index, radial_integral_order
            integer, intent(in) :: bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code
            real(real64), intent(in) :: coefficient
        end subroutine collect_breit_angular_coefficient
    end interface
contains
    subroutine trace_breit_angular_coefficient(bra_csf_index, ket_csf_index, labels, coefficient)
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        integer, intent(in) :: bra_csf_index, ket_csf_index, labels(6)
        real(real64), intent(in) :: coefficient

        call ensure_debug_output()
        write (angular_debug_unit, '(2(1x,1i2),4(1x,i2,a2),1x,1i2,1x,1i2,1x,es20.12e3)') &
            bra_csf_index, ket_csf_index, &
            orbital_principal_n(labels(1)), orbital_symmetry_labels(labels(1)), &
            orbital_principal_n(labels(2)), orbital_symmetry_labels(labels(2)), &
            orbital_principal_n(labels(3)), orbital_symmetry_labels(labels(3)), &
            orbital_principal_n(labels(4)), orbital_symmetry_labels(labels(4)), labels(5), labels(6), coefficient
    end subroutine trace_breit_angular_coefficient

    ! Labels are the four ordered orbitals, radial order and signed integral type.
    subroutine store_breit_angular_coefficient(labels, coefficient)
        use angular_coefficient_buffer_state, only: angular_buffer_capacity, angular_coefficient_count, &
            angular_coefficient_labels, angular_coefficients
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        integer, intent(in) :: labels(6)
        real(real64), intent(in) :: coefficient

        angular_coefficient_count = angular_coefficient_count + 1
        if (angular_coefficient_count > angular_buffer_capacity) call manage_angular_coefficient_buffer(2)
        angular_coefficient_labels(:,angular_coefficient_count) = labels
        angular_coefficients(angular_coefficient_count) = coefficient
    end subroutine store_breit_angular_coefficient
end module breit_angular_coefficient_buffer
