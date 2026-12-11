! Look up a precomputed type-2 Breit integral by packed quartet within its rank interval.
module breit_radial_integral_2_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_radial_integral_2
contains

    subroutine breit_radial_integral_2 (orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_rank,radial_integral_value)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use breit_integral_tables, only: breit_integral_indices_2, breit_integral_values_2
        use orbital_csf_basis,           only: orbital_count
        use breit_rank_offsets, only: second_breit_integral_group_offsets
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_b, orbital_c, orbital_d, radial_integral_rank
        real(real64), intent(out) :: radial_integral_value

        ! Local declarations
        integer :: packing_radix, packed_integral_index, table_position, search_upper_index, search_lower_index, &
            & search_midpoint_index

        packing_radix = orbital_count + 1

        packed_integral_index = ((orbital_a*packing_radix+orbital_b)*packing_radix+orbital_c)*packing_radix+orbital_d
        search_lower_index = second_breit_integral_group_offsets(radial_integral_rank)
        search_upper_index = second_breit_integral_group_offsets(radial_integral_rank+1) - 1

        if (packed_integral_index < breit_integral_indices_2(search_lower_index) .or. &
            packed_integral_index > breit_integral_indices_2(search_upper_index)) then
            write(error_unit,*) "Something wrong in breit_radial_integral_2"
            stop
        end if
        ! Search the sorted labels for the requested integral.
        do while (search_upper_index-search_lower_index > 1)
            search_midpoint_index = (search_upper_index+search_lower_index)/2
            if (breit_integral_indices_2(search_midpoint_index) > packed_integral_index) then
                search_upper_index = search_midpoint_index
            else
                search_lower_index = search_midpoint_index
            end if
        end do
        if (packed_integral_index == breit_integral_indices_2(search_upper_index)) then
            table_position = search_upper_index
        else if (packed_integral_index == breit_integral_indices_2(search_lower_index)) then
            table_position = search_lower_index
        else
            write(error_unit,*) radial_integral_rank,orbital_a,orbital_b,orbital_c,orbital_d,packed_integral_index
            write(error_unit,*) "breit_radial_integral_2 Integral not found"
            stop
        end if

        radial_integral_value = breit_integral_values_2(table_position)
        return
    end subroutine breit_radial_integral_2
end module breit_radial_integral_2_interface
