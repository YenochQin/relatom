! Evaluate the radial Vinti integral used in the specific mass shift.
module calculate_vinti_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_vinti_integral
contains

    ! Cache the Vinti integral for the ordered orbital pair.
    subroutine calculate_vinti_integral (first_orbital,second_orbital,radial_integral_value)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use radial_integral_cache, only: grow_radial_integral_cache
        use vinti_integral_table, only: first_vinti_lookup, vinti_integral_indices, vinti_integral_capacity, &
            vinti_integral_count, vinti_integral_values

        ! Procedure interfaces
        use vinti_radial_integral_interface, only: vinti_radial_integral
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_orbital, second_orbital
        real(real64), intent(out) :: radial_integral_value

        ! Local constants

        ! Local declarations
        integer :: storage_status
        logical :: found
        integer :: packed_integral_index, table_position, search_upper_index, search_lower_index, search_midpoint_index, &
            & new_integral_capacity, shifted_entry_index
        ! Pack the two orbital indices in base orbital_index_radix.
        packed_integral_index = first_orbital*orbital_index_radix+second_orbital
        if (.not. first_vinti_lookup) then
            if (packed_integral_index > vinti_integral_indices(vinti_integral_count)) then
                found = .false.
                table_position = vinti_integral_count
            else if (packed_integral_index < vinti_integral_indices(1)) then
                found = .false.
                table_position = 0
            else
                ! Search the sorted labels for the requested integral.
                search_upper_index = vinti_integral_count
                search_lower_index = 1
                do while (search_upper_index-search_lower_index > 1)
                    search_midpoint_index = (search_upper_index+search_lower_index)/2
                    if (vinti_integral_indices(search_midpoint_index) > packed_integral_index) then
                        search_upper_index = search_midpoint_index
                    else
                        search_lower_index = search_midpoint_index
                    end if
                end do
                if (packed_integral_index == vinti_integral_indices(search_upper_index)) then
                    found = .true.
                    table_position = search_upper_index
                else if (packed_integral_index == vinti_integral_indices(search_lower_index)) then
                    found = .true.
                    table_position = search_lower_index
                else
                    found = .false.
                    table_position = search_lower_index
                end if

            end if
            if (found) then
                radial_integral_value = vinti_integral_values(table_position)
            else
                ! Index not found; compute the integral
                radial_integral_value = vinti_radial_integral (first_orbital,second_orbital)
                vinti_integral_count = vinti_integral_count+1
                ! Grow the table by half its current capacity when another pair will not fit.
                if (vinti_integral_count > vinti_integral_capacity) then
                    new_integral_capacity = vinti_integral_capacity+vinti_integral_capacity/2
                    call grow_radial_integral_cache(vinti_integral_indices, vinti_integral_values, &
                        vinti_integral_count-1, new_integral_capacity)
                    vinti_integral_capacity = new_integral_capacity
                end if
                do shifted_entry_index = vinti_integral_count,table_position+2,-1
                    vinti_integral_indices(shifted_entry_index) = vinti_integral_indices(shifted_entry_index-1)
                    vinti_integral_values(shifted_entry_index) = vinti_integral_values(shifted_entry_index-1)
                end do
                vinti_integral_indices(table_position+1) = packed_integral_index
                vinti_integral_values(table_position+1) = radial_integral_value
            end if
        else
            first_vinti_lookup = .false.
            vinti_integral_capacity = 2
            allocate(vinti_integral_indices(vinti_integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "calculate_vinti_integral: cannot allocate vinti_integral_indices"
            allocate(vinti_integral_values(vinti_integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "calculate_vinti_integral: cannot allocate vinti_integral_values"
            radial_integral_value = vinti_radial_integral (first_orbital,second_orbital)
            vinti_integral_count = 1
            vinti_integral_indices(1) = packed_integral_index
            vinti_integral_values(1) = radial_integral_value
        end if
        return
    end subroutine calculate_vinti_integral
end module calculate_vinti_integral_interface
