module radial_difference_coefficients
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    integer, parameter :: scf_origin_last = 6

    ! Module state
    ! Partial-panel Newton-Cotes weights are indexed by sample and upper integration node.
    ! The five-point table omits the first sample because the Hartree integrand vanishes there.
    real(real64) :: five_point_weights(2:5, 2:4)
    real(real64) :: six_point_weights(6, 2:6)
contains
    ! Interval i -> i+1, evaluated only on the old spinor's valid support.
    ! Preserve the sixth-order edge stencil and subtract the seventh
    ! difference wherever all eight samples exist.
    pure real(real64) function deferred_correction(z,i) result(value)
        real(real64), intent(in) :: z(:)
        integer, intent(in) :: i
        real(real64), parameter :: weight = 1.0_real64/120.0_real64

        value = 0
        if (i<scf_origin_last .or. i>size(z)-3) return
        value = weight*(z(i+3)-z(i-2)) - (15*weight)*(z(i+2)-z(i-1)) + (40*weight)*(z(i+1)-z(i))
        if (i<=size(z)-4) then
            value = value - ((z(i+4)-z(i-3)) - 7*(z(i+3)-z(i-2)) + &
                21*(z(i+2)-z(i-1)) - 35*(z(i+1)-z(i)))/840
        end if
    end function deferred_correction
end module radial_difference_coefficients
