! Form finite-difference deferred corrections for the radial integration source.
module calculate_deferred_corrections_interface
    ! Module dependencies
    use iso_fortran_env, only: real64
    use radial_difference_coefficients, only: scf_origin_last
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_deferred_corrections, deferred_correction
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

    subroutine calculate_deferred_corrections(orbital_index)
        ! Module dependencies
        use radial_dirac_workspace, only: large_deferred_correction, small_deferred_correction
        use radial_grid_state, only: radial_point_count
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index

        integer :: i, last

        last = orbitals%last_grid_index(orbital_index)
        large_deferred_correction(:radial_point_count) = 0
        small_deferred_correction(:radial_point_count) = 0
        do i=scf_origin_last,last-3
            large_deferred_correction(i) = deferred_correction(orbitals%large_components(:last,orbital_index),i)
            small_deferred_correction(i) = deferred_correction(orbitals%small_components(:last,orbital_index),i)
        end do
    end subroutine calculate_deferred_corrections
end module calculate_deferred_corrections_interface
