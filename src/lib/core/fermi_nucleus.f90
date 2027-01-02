! Local value built from complete, same-unit lengths after input or MPI broadcast.
module fermi_nucleus
    use, intrinsic :: iso_fortran_env, only: real64
    use mathematical_constants, only: pi_squared
    use alternating_exponential_series, only: evaluate_alternating_exponential_series
    implicit none (type, external)
    private
    public :: fermi_profile, surface_thickness, surface_diffuseness_from_thickness, half_surface_thickness

    type, public :: fermi_profile_t
        real(real64) :: radius, diffuseness, ratio, ratio_squared, ratio_cubed
        real(real64) :: origin_square_sum, origin_cube_sum
    contains
        procedure :: potential_normalization
        procedure :: density_normalization
    end type
contains
    function fermi_profile(radius, diffuseness) result(profile)
        real(real64), intent(in) :: radius, diffuseness
        type(fermi_profile_t) :: profile
        real(real64) :: radius_over_diffuseness

        profile%radius = radius
        profile%diffuseness = diffuseness
        profile%ratio = diffuseness/radius
        profile%ratio_squared = profile%ratio*profile%ratio
        profile%ratio_cubed = profile%ratio_squared*profile%ratio
        ! The series argument uses an independent division, not the reciprocal of ratio.
        radius_over_diffuseness = radius/diffuseness
        call evaluate_alternating_exponential_series(-radius_over_diffuseness, profile%origin_square_sum, &
            profile%origin_cube_sum)
    end function

    ! Keep the two original evaluation orders. The potential also uses the signed correction separately.
    pure subroutine potential_normalization(self, six_ratio_cubed, correction, normalization)
        class(fermi_profile_t), intent(in) :: self
        real(real64), intent(out) :: six_ratio_cubed, correction, normalization

        six_ratio_cubed = 6.0_real64*self%ratio_cubed
        correction = -six_ratio_cubed*self%origin_cube_sum
        normalization = 1.0_real64 + self%ratio_squared*pi_squared + correction
    end subroutine

    pure real(real64) function density_normalization(self) result(normalization)
        class(fermi_profile_t), intent(in) :: self

        normalization = 1.0_real64 + pi_squared*self%ratio_squared - 6.0_real64*self%ratio_cubed*self%origin_cube_sum
    end function

    elemental real(real64) function surface_thickness(diffuseness)
        real(real64), intent(in) :: diffuseness

        surface_thickness = diffuseness*4.0_real64*log(3.0_real64)
    end function

    elemental real(real64) function surface_diffuseness_from_thickness(thickness)
        real(real64), intent(in) :: thickness

        surface_diffuseness_from_thickness = thickness/(4.0_real64*log(3.0_real64))
    end function

    elemental real(real64) function half_surface_thickness(diffuseness)
        real(real64), intent(in) :: diffuseness

        half_surface_thickness = 2.0_real64*log(3.0_real64)*diffuseness
    end function
end module fermi_nucleus
