! Trace all Breit weights before applying the CI storage cutoff.
subroutine collect_breit_angular_coefficient(bra_csf_index, ket_csf_index, radial_integral_order, bra_orbital_1, bra_orbital_2, &
    ket_orbital_1, ket_orbital_2, integral_type_code, coefficient)
    use, intrinsic :: iso_fortran_env, only: real64
    use breit_angular_coefficient_buffer, only: store_breit_angular_coefficient, trace_breit_angular_coefficient
    use debug_output_settings, only: angular_coefficient_debug_flag
    use numeric_constants, only: angular_tolerance
    implicit none (type, external)

    ! Arguments
    integer, intent(in) :: bra_csf_index, ket_csf_index, radial_integral_order
    integer, intent(in) :: bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code
    real(real64), intent(in) :: coefficient
    integer :: labels(6)

    labels = [bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, radial_integral_order, integral_type_code]
    if (angular_coefficient_debug_flag /= 0) call trace_breit_angular_coefficient(bra_csf_index, ket_csf_index, labels, coefficient)
    if (abs(coefficient) > angular_tolerance) call store_breit_angular_coefficient(labels, coefficient)
end subroutine collect_breit_angular_coefficient
