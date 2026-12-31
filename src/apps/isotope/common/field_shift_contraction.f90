! Apply identical screening and multiplication order to generated and cached pairs.
module field_shift_contraction
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use orbital_csf_basis, only: csf_count
    use numeric_constants, only: matrix_element_screening_cutoff => property_cutoff
    use eigenstate_expansions, only: csf_mixing_coefficients
    use selected_level_indices, only: active_level_count
    use isotope_fixed_groups, only: level_density_profiles
    use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
        radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level
    implicit none (type, external)
    private
    public :: contract_field_pair
contains
    subroutine contract_field_pair(column,row,density,total_nms,radius,radius_squared,inverse_radius, &
            inverse_radius_squared,leading_nms,profile,level_range)
        integer, intent(in) :: column,row
        real(real64), intent(in) :: density,total_nms,radius,radius_squared,inverse_radius,inverse_radius_squared,leading_nms
        real(real64), optional, intent(in) :: profile(:)
        integer, optional, intent(in) :: level_range(2)
        real(real64) :: elements(7), weight, product
        integer :: first,last,level,offset,point
        logical :: finite

        elements = [density,total_nms,radius,radius_squared,inverse_radius,inverse_radius_squared,leading_nms]
        if (all(abs(elements) <= matrix_element_screening_cutoff)) then
            if (.not. present(profile)) return
            if (all(abs(profile) <= matrix_element_screening_cutoff)) return
        end if

        first = 1
        last = active_level_count
        if (present(level_range)) then
            ! Structural zeros must still participate in products with NaN/Inf.
            if (level_range(1) > 1 .or. level_range(2) < last) then
                finite = all(ieee_is_finite(elements))
                if (present(profile)) finite = finite .and. all(ieee_is_finite(profile))
                if (finite) then
                    first = level_range(1)
                    last = level_range(2)
                end if
            end if
        end if

        weight = merge(1.0_real64,2.0_real64,column == row)
        do level = first,last
            offset = (level-1)*csf_count
            product = weight*csf_mixing_coefficients(column+offset)*csf_mixing_coefficients(row+offset)
            contact_density_by_level(level) = contact_density_by_level(level) + product*density
            total_nms_by_level(level) = total_nms_by_level(level) + product*total_nms
            radius_by_level(level) = radius_by_level(level) + product*radius
            radius_squared_by_level(level) = radius_squared_by_level(level) + product*radius_squared
            inverse_radius_by_level(level) = inverse_radius_by_level(level) + product*inverse_radius
            inverse_radius_squared_by_level(level) = inverse_radius_squared_by_level(level) + product*inverse_radius_squared
            leading_nms_by_level(level) = leading_nms_by_level(level) + product*leading_nms
            if (present(profile)) then
                do point = 2,size(profile)
                    level_density_profiles(level,point) = level_density_profiles(level,point) + product*profile(point)
                end do
            end if
        end do
    end subroutine
end module field_shift_contraction
