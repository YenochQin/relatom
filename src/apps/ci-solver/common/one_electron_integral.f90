! Look up or evaluate the one-electron contribution to the Hamiltonian.
module one_electron_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: one_electron_integral
contains

    ! Canonicalize the orbital pair in place and cache its one-electron Hamiltonian integral.
    subroutine one_electron_integral (first_orbital,second_orbital,radial_integral_value)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix
        use radial_integral_cache, only: grow_radial_integral_cache
        use coulomb_integral_table, only: first_coulomb_integral_lookup, coulomb_integral_indices, coulomb_integral_count, &
            coulomb_integral_capacity, coulomb_integral_values
        use one_electron_radial_integral, only: integrate_one_electron_radial
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: first_orbital, second_orbital
        real(real64), intent(out) :: radial_integral_value

        ! Local declarations
        integer :: storage_status
        logical ::  found
        integer :: shifted_entry_index, packed_integral_index, table_position, search_upper_index, search_lower_index, &
            search_midpoint_index, &
            new_integral_capacity, orbital_swap_temp
        ! Ensure that the indices are in `canonical' order
        if (first_orbital > second_orbital) then
            orbital_swap_temp = second_orbital
            second_orbital = first_orbital
            first_orbital = orbital_swap_temp
        end if
        ! Pack the two orbital indices in base orbital_index_radix.
        packed_integral_index = first_orbital*orbital_index_radix+second_orbital
        if (.not. first_coulomb_integral_lookup) then
            if (packed_integral_index > coulomb_integral_indices(coulomb_integral_count)) then
                found = .false.
                table_position = coulomb_integral_count
            else if (packed_integral_index < coulomb_integral_indices(1)) then
                found = .false.
                table_position = 0
            else
                ! Search the sorted labels for the requested integral.
                search_upper_index = coulomb_integral_count
                search_lower_index = 1
                do while (search_upper_index-search_lower_index > 1)
                    search_midpoint_index = (search_upper_index+search_lower_index)/2
                    if (coulomb_integral_indices(search_midpoint_index) > packed_integral_index) then
                        search_upper_index = search_midpoint_index
                    else
                        search_lower_index = search_midpoint_index
                    end if
                end do
                if (packed_integral_index == coulomb_integral_indices(search_upper_index)) then
                    found = .true.
                    table_position = search_upper_index
                else if (packed_integral_index == coulomb_integral_indices(search_lower_index)) then
                    found = .true.
                    table_position = search_lower_index
                else
                    found = .false.
                    table_position = search_lower_index
                end if

            end if
            if (found) then
                radial_integral_value = coulomb_integral_values(table_position)
            else
                ! Index not found; compute the integral
                radial_integral_value = integrate_one_electron_radial (first_orbital,second_orbital,0)
                coulomb_integral_count = coulomb_integral_count+1
                ! Grow the table by half its current capacity when another pair will not fit.
                if (coulomb_integral_count > coulomb_integral_capacity) then
                    new_integral_capacity = coulomb_integral_capacity+coulomb_integral_capacity/2
                    call grow_radial_integral_cache(coulomb_integral_indices, coulomb_integral_values, &
                        coulomb_integral_count-1, new_integral_capacity)
                    coulomb_integral_capacity = new_integral_capacity
                end if
                do shifted_entry_index = coulomb_integral_count,table_position+2,-1
                    coulomb_integral_indices(shifted_entry_index) = coulomb_integral_indices(shifted_entry_index-1)
                    coulomb_integral_values(shifted_entry_index) = coulomb_integral_values(shifted_entry_index-1)
                end do
                coulomb_integral_indices(table_position+1) = packed_integral_index
                coulomb_integral_values(table_position+1) = radial_integral_value
            end if
        else
            first_coulomb_integral_lookup = .false.
            coulomb_integral_capacity = 2
            allocate(coulomb_integral_indices(coulomb_integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "one_electron_integral: cannot allocate coulomb_integral_indices"
            allocate(coulomb_integral_values(coulomb_integral_capacity), stat=storage_status)
            if (storage_status /= 0) error stop "one_electron_integral: cannot allocate coulomb_integral_values"
            radial_integral_value = integrate_one_electron_radial (first_orbital,second_orbital,0)
            coulomb_integral_count = 1
            coulomb_integral_indices(1) = packed_integral_index
            coulomb_integral_values(1) = radial_integral_value
        end if
        return
    end subroutine one_electron_integral
end module one_electron_integral_interface
