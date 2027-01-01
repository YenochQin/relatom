! The CI Breit emission cutoff is applied before appending a weight.
subroutine collect_breit_angular_coefficient(count,radial_integral_order, bra_orbital_1, bra_orbital_2, &
    ket_orbital_1, ket_orbital_2, integral_type_code, coefficient)
    use, intrinsic :: iso_fortran_env, only: real64
    use breit_angular_coefficient_buffer, only: store_breit_angular_coefficient
    use angular_screening, only: keep_angular_weight
    implicit none (type, external)

    ! Arguments
    integer, intent(inout) :: count
    integer, intent(in) :: radial_integral_order
    integer, intent(in) :: bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code
    real(real64), intent(in) :: coefficient
    integer :: labels(6)

    labels = [bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, radial_integral_order, integral_type_code]
    if (keep_angular_weight(coefficient)) call store_breit_angular_coefficient(count,labels,coefficient)
end subroutine collect_breit_angular_coefficient
