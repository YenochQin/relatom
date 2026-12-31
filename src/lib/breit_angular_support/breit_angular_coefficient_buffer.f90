module breit_angular_coefficient_buffer
    use, intrinsic :: iso_fortran_env, only: real64
    use angular_term_storage, only: store_breit_angular_coefficient=>append_term
    implicit none (type, external)
    private
    public :: collect_breit_angular_coefficient, store_breit_angular_coefficient

    ! The application can supply its own external collector when linking.
    interface
        subroutine collect_breit_angular_coefficient(count,radial_integral_order, &
            bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code, coefficient)
            import real64
            implicit none (type, external)
            integer, intent(inout) :: count
            integer, intent(in) :: radial_integral_order
            integer, intent(in) :: bra_orbital_1, bra_orbital_2, ket_orbital_1, ket_orbital_2, integral_type_code
            real(real64), intent(in) :: coefficient
        end subroutine collect_breit_angular_coefficient
    end interface
end module breit_angular_coefficient_buffer
