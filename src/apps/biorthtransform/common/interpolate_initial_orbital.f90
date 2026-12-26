module interpolate_initial_orbital_interface
    use input_error_handling, only: abort_input
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private
    public :: interpolate_initial_orbital
contains

    ! Interpolate both initial-state radial components onto the working grid using Aitken's algorithm.
    ! See F. B. Hildebrand, Introduction to Numerical Analysis, 2nd ed. (1974).
    ! Zero the tail and normalize the interpolated orbital. Return its squared norm before normalization.
    subroutine interpolate_initial_orbital(source_large_component, source_small_component, source_radial_grid, &
        orbital_index, original_norm_squared, abort_handler)
        ! Module dependencies
        use radial_orbital_interpolation, only: interpolation_extent, normalization_scale
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state,           only: working_tolerance
        use radial_grid_state, only: radial_point_count, radial_grid
        use radial_wavefunctions, only: initial_radial_orbitals

        ! Procedure interfaces
        use initial_state_radial_integral_interface, only: initial_state_radial_integral
        implicit none (type, external)

        ! Arguments
        procedure(abort_input), optional :: abort_handler
        integer, intent(in) :: orbital_index
        real(real64) , intent(out) :: original_norm_squared
        real(real64), intent(in) :: source_large_component(:), source_small_component(:), source_radial_grid(:)

        ! Local constants
        integer, parameter :: maximum_stencil_size = 13

        ! Local declarations
        integer :: source_grid_size, stencil_size
        integer :: radial_index, last_target_index, lower_bracket_index, unconverged_point_count, stencil_row, &
            & search_or_table_index, upper_bracket_index, search_lower_bound, search_upper_bound, nearest_unused_index, &
            current_cell, diagonal_cell, previous_cell, first_tail_index
        real(real64) :: stencil_nodes(maximum_stencil_size), node_offsets(maximum_stencil_size)
        real(real64) :: large_component_table((maximum_stencil_size*(maximum_stencil_size + 1))/2), &
            & small_component_table((maximum_stencil_size*(maximum_stencil_size + 1))/2)
        real(real64) :: target_radius, previous_large_estimate, &
            & previous_small_estimate, nearest_offset, candidate_offset, previous_node_offset, current_node_offset&
            , inverse_node_separation, large_estimate, small_estimate, large_relative_change, small_relative_change, &
                & normalization_factor
        logical :: found_candidate
        logical :: selected_nodes(size(source_radial_grid))

        source_grid_size = size(source_radial_grid)
        last_target_index = interpolation_extent(source_large_component, source_small_component, source_radial_grid, &
            .false., "interpolate_initial_orbital", abort_handler)
        initial_radial_orbitals%large_components(1,orbital_index) = 0.0_real64
        initial_radial_orbitals%small_components(1,orbital_index) = 0.0_real64
        initial_radial_orbitals%last_grid_index(orbital_index) = last_target_index
        lower_bracket_index = 0
        unconverged_point_count = 0
        stencil_size = min(maximum_stencil_size, source_grid_size)
        do radial_index = 2, last_target_index
            target_radius = radial_grid(radial_index)
            stencil_row = 0
            previous_large_estimate = 0.0_real64
            previous_small_estimate = 0.0_real64
            ! Determine the nearest two grid points bounding the present
            ! grid point
            do
                search_or_table_index = lower_bracket_index + 1
                if (.not. (source_radial_grid(search_or_table_index) < target_radius)) exit
                lower_bracket_index = search_or_table_index
            end do
            upper_bracket_index = search_or_table_index
            ! Clear relevant piece of use-indicator array
            search_lower_bound = max(lower_bracket_index - stencil_size,1)
            search_upper_bound = min(upper_bracket_index + stencil_size,source_grid_size)
            selected_nodes(search_lower_bound:search_upper_bound) = .false.
            ! Determine next-nearest grid point
            do
                stencil_row = stencil_row + 1
                search_lower_bound = max(lower_bracket_index - stencil_row + 1,1)
                search_upper_bound = min(upper_bracket_index + stencil_row - 1,source_grid_size)
                found_candidate = .false.
                do search_or_table_index = search_lower_bound, search_upper_bound
                    if (selected_nodes(search_or_table_index)) cycle
                    if (.not.found_candidate) then
                        nearest_offset = source_radial_grid(search_or_table_index) - target_radius
                        nearest_unused_index = search_or_table_index
                        found_candidate = .true.
                    else
                        candidate_offset = source_radial_grid(search_or_table_index) - target_radius
                        if (abs(candidate_offset) < abs(nearest_offset)) then
                            nearest_offset = candidate_offset
                            nearest_unused_index = search_or_table_index
                        end if
                    end if
                end do
                selected_nodes(nearest_unused_index) = .true.
                stencil_nodes(stencil_row) = source_radial_grid(nearest_unused_index)
                node_offsets(stencil_row) = nearest_offset
                ! Extend the packed triangular Aitken tables for both components.
                do search_or_table_index = 1, stencil_row
                    current_cell = packed_triangle_index(stencil_row,search_or_table_index)
                    if (search_or_table_index == 1) then
                        large_component_table(current_cell) = source_large_component(nearest_unused_index)
                        small_component_table(current_cell) = source_small_component(nearest_unused_index)
                    else
                        diagonal_cell = packed_triangle_index(search_or_table_index - 1,search_or_table_index - 1)
                        previous_cell = packed_triangle_index(stencil_row,search_or_table_index - 1)
                        previous_node_offset = node_offsets(search_or_table_index-1)
                        current_node_offset = node_offsets(stencil_row)
                        inverse_node_separation = 1.0_real64/(stencil_nodes(stencil_row)-stencil_nodes(search_or_table_index-1))
                        large_component_table(current_cell) = &
                            & (large_component_table(diagonal_cell)*current_node_offset &
                            & - large_component_table(previous_cell)*previous_node_offset)*inverse_node_separation
                        small_component_table(current_cell) = &
                            & (small_component_table(diagonal_cell)*current_node_offset &
                            & - small_component_table(previous_cell)*previous_node_offset)*inverse_node_separation
                    end if
                end do
                ! Check for convergence
                diagonal_cell = packed_triangle_index(stencil_row,stencil_row)
                large_estimate = large_component_table(diagonal_cell)
                small_estimate = small_component_table(diagonal_cell)
                if (large_estimate==0.0_real64 .or. small_estimate==0.0_real64) then
                    if (stencil_row < stencil_size) cycle
                    initial_radial_orbitals%large_components(radial_index,orbital_index) = large_estimate
                    initial_radial_orbitals%small_components(radial_index,orbital_index) = small_estimate

                else
                    large_relative_change = abs((large_estimate - previous_large_estimate)/large_estimate)
                    small_relative_change = abs((small_estimate - previous_small_estimate)/small_estimate)
                    if (small_relative_change<working_tolerance .and. large_relative_change<working_tolerance) then
                        initial_radial_orbitals%large_components(radial_index,orbital_index) = large_estimate
                        initial_radial_orbitals%small_components(radial_index,orbital_index) = small_estimate
                    else
                        previous_large_estimate = large_estimate
                        previous_small_estimate = small_estimate
                        if (stencil_row < stencil_size) cycle
                        initial_radial_orbitals%large_components(radial_index,orbital_index) = large_estimate
                        initial_radial_orbitals%small_components(radial_index,orbital_index) = small_estimate
                        unconverged_point_count = unconverged_point_count + 1

                    end if
                end if
                exit
            end do
        end do
        ! Zero the tail beyond the last interpolated point.
        first_tail_index = last_target_index + 1
        initial_radial_orbitals%large_components(first_tail_index:radial_point_count,orbital_index) = 0.0_real64
        initial_radial_orbitals%small_components(first_tail_index:radial_point_count,orbital_index) = 0.0_real64
        if (rmcdhf_debug_flags(3) .and. unconverged_point_count>0) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,"interpolate_initial_orbital: Interpolation procedure not converged to",1es20.12e3,&
                &" for ",1i3," of ",1i3," tabulation points")') working_tolerance, unconverged_point_count, last_target_index
        end if
        ! Use the k=0 self-overlap to normalize both components together.
        original_norm_squared = initial_state_radial_integral(orbital_index,orbital_index,0)
        normalization_factor = normalization_scale(original_norm_squared, "interpolate_initial_orbital", abort_handler)
        initial_radial_orbitals%large_components(:last_target_index,orbital_index) = &
            initial_radial_orbitals%large_components(:last_target_index,orbital_index)*normalization_factor
        initial_radial_orbitals%small_components(:last_target_index,orbital_index) = &
            initial_radial_orbitals%small_components(:last_target_index,orbital_index)*normalization_factor
    contains

        integer function packed_triangle_index (row_index, column_index)
            ! Arguments
            integer, intent(in) :: row_index
            integer, intent(in) :: column_index
            packed_triangle_index = (row_index*(row_index - 1))/2 + column_index
            return
        end function packed_triangle_index
    end subroutine interpolate_initial_orbital
end module interpolate_initial_orbital_interface
