! Integrate the vacuum-polarization potential between two orbitals.
module calculate_vacuum_polarization_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_vacuum_polarization_integral
contains

    ! Canonicalize the orbital pair in place and cache its vacuum-polarization matrix element.
    subroutine calculate_vacuum_polarization_integral (first_orbital,second_orbital,radial_integral_value)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use radial_integral_cache, only: grow_radial_integral_cache
        use vacuum_polarization_integral_table, only: vacuum_polarization_integral_indices, &
            vacuum_polarization_integral_values, first_vacuum_polarization_lookup, vacuum_polarization_integral_capacity, &
            vacuum_polarization_integral_count

        ! Procedure interfaces
        use vacuum_polarization_integral_interface, only: vacuum_polarization_integral
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: first_orbital, second_orbital
        real(real64), intent(out) :: radial_integral_value

        ! Local constants

        ! Local declarations
        integer :: storage_status
        logical :: found
        integer :: orbital_swap_temp, packed_integral_index, table_position, search_upper_index, search_lower_index, &
            & search_midpoint_index, new_integral_capacity, shifted_entry_index
        ! Ensure that the indices are in `canonical' order
        if (first_orbital > second_orbital) then
            orbital_swap_temp = second_orbital
            second_orbital = first_orbital
            first_orbital = orbital_swap_temp
        end if
        ! Pack the two orbital indices in base orbital_index_radix.
        packed_integral_index = first_orbital*orbital_index_radix+second_orbital
        if (.not. first_vacuum_polarization_lookup) then
            if (packed_integral_index > vacuum_polarization_integral_indices(vacuum_polarization_integral_count)) then
                found = .false.
                table_position = vacuum_polarization_integral_count
            else if (packed_integral_index < vacuum_polarization_integral_indices(1)) then
                found = .false.
                table_position = 0
            else
                ! Search the sorted labels for the requested integral.
                search_upper_index = vacuum_polarization_integral_count
                search_lower_index = 1
                do while (search_upper_index-search_lower_index > 1)
                    search_midpoint_index = (search_upper_index+search_lower_index)/2
                    if (vacuum_polarization_integral_indices(search_midpoint_index) > packed_integral_index) then
                        search_upper_index = search_midpoint_index
                    else
                        search_lower_index = search_midpoint_index
                    end if
                end do
                if (packed_integral_index == vacuum_polarization_integral_indices(search_upper_index)) then
                    found = .true.
                    table_position = search_upper_index
                else if (packed_integral_index == vacuum_polarization_integral_indices(search_lower_index)) then
                    found = .true.
                    table_position = search_lower_index
                else
                    found = .false.
                    table_position = search_lower_index
                end if

            end if
            if (found) then
                radial_integral_value = vacuum_polarization_integral_values(table_position)
            else
                ! Index not found; compute the integral
                radial_integral_value = vacuum_polarization_integral (first_orbital,second_orbital)
                vacuum_polarization_integral_count = vacuum_polarization_integral_count+1
                ! Grow the table by half its current capacity when another pair will not fit.
                if (vacuum_polarization_integral_count > vacuum_polarization_integral_capacity) then
                    new_integral_capacity = vacuum_polarization_integral_capacity+vacuum_polarization_integral_capacity/2
                    call grow_radial_integral_cache(vacuum_polarization_integral_indices, vacuum_polarization_integral_values, &
                        vacuum_polarization_integral_count-1, new_integral_capacity)
                    vacuum_polarization_integral_capacity = new_integral_capacity
                end if
                do shifted_entry_index = vacuum_polarization_integral_count,table_position+2,-1
                    vacuum_polarization_integral_indices(shifted_entry_index) = &
                        vacuum_polarization_integral_indices(shifted_entry_index-1)
                    vacuum_polarization_integral_values(shifted_entry_index) = &
                        vacuum_polarization_integral_values(shifted_entry_index-1)
                end do
                vacuum_polarization_integral_indices(table_position+1) = packed_integral_index
                vacuum_polarization_integral_values(table_position+1) = radial_integral_value
            end if
        else
            first_vacuum_polarization_lookup = .false.
            vacuum_polarization_integral_capacity = 2
            allocate(vacuum_polarization_integral_indices(vacuum_polarization_integral_capacity), stat=storage_status)
            if (storage_status /= 0) &
                error stop "calculate_vacuum_polarization_integral: cannot allocate vacuum_polarization_integral_indices"
            allocate(vacuum_polarization_integral_values(vacuum_polarization_integral_capacity), stat=storage_status)
            if (storage_status /= 0) &
                error stop "calculate_vacuum_polarization_integral: cannot allocate vacuum_polarization_integral_values"
            radial_integral_value = vacuum_polarization_integral (first_orbital,second_orbital)
            vacuum_polarization_integral_count = 1
            vacuum_polarization_integral_indices(1) = packed_integral_index
            vacuum_polarization_integral_values(1) = radial_integral_value
        end if
        return
    end subroutine calculate_vacuum_polarization_integral
end module calculate_vacuum_polarization_integral_interface
