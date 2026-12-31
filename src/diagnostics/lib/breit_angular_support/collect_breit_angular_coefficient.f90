! Record every Breit weight, including zero, in the default angular buffer.
subroutine collect_breit_angular_coefficient(bra_csf_index,ket_csf_index, radial_integral_order, bra_orbital_1, bra_orbital_2, &
    ket_orbital_1, ket_orbital_2, integral_type_code, coefficient)
    use, intrinsic :: iso_fortran_env, only: real64
    use breit_angular_coefficient_buffer, only: store_breit_angular_coefficient
    use breit_angular_coefficient_buffer, only: trace_breit_angular_coefficient
    use debug_output_settings, only: angular_coefficient_debug_flag
    implicit none (type, external)

    ! Arguments
    integer, intent(in) :: bra_csf_index,ket_csf_index, radial_integral_order
    integer, intent(in) :: bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code
    real(real64), intent(in) :: coefficient
    integer :: labels(6)

    labels = [bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, radial_integral_order, integral_type_code]
    if (angular_coefficient_debug_flag /= 0) call trace_breit_angular_coefficient(bra_csf_index, ket_csf_index, labels, coefficient)
    call store_breit_angular_coefficient(labels, coefficient)
end subroutine collect_breit_angular_coefficient
