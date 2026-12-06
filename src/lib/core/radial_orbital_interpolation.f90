! Transfer both components of a radial orbital to the current grid and renormalize them.
module radial_orbital_interpolation
    use input_error_handling, only: abort_input, fail_input_io
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private
    public :: interpolate_radial_orbital
    public :: interpolation_extent, normalization_scale
contains
    integer function interpolation_extent(p, q, radii, include_outer_point, context, abort_handler) result(last)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use radial_grid_state, only: radial_grid, radial_point_count
        real(real64), intent(in) :: p(:), q(:), radii(:)
        logical, intent(in) :: include_outer_point
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler
        integer :: count

        count = size(radii)
        if (size(p) /= count .or. size(q) /= count) &
            call fail_input_io(0, -1, context//": source arrays must have the same length", abort_handler)
        if (count < 2) call fail_input_io(0, -1, context//": source grid must have at least two points", abort_handler)
        if (.not.all(ieee_is_finite(radii)) .or. .not.all(ieee_is_finite(p)) .or. .not.all(ieee_is_finite(q))) &
            call fail_input_io(0, -1, context//": nonfinite source data", abort_handler)
        if (any(radii(2:) <= radii(:count-1))) &
            call fail_input_io(0, -1, context//": source grid must increase strictly", abort_handler)
        if (radial_point_count >= 1) then
            if (radii(count) > radial_grid(radial_point_count)) &
                call fail_input_io(0, -1, context//": Grid of insufficient extent", abort_handler)
        end if
        last = radial_point_count
        if (.not.include_outer_point) last = last - 1
        do while (last >= 3)
            if (radial_grid(last) <= radii(count)) return
            last = last - 1
        end do
        call fail_input_io(0, -1, context//": fewer than three supported target points", abort_handler)
    end function interpolation_extent

    real(real64) function normalization_scale(norm_squared, context, abort_handler)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        real(real64), intent(in) :: norm_squared
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler

        if (.not.ieee_is_finite(norm_squared)) &
            call fail_input_io(0, -1, context//": nonfinite orbital norm", abort_handler)
        if (norm_squared <= 0.0_real64) &
            call fail_input_io(0, -1, context//": orbital norm must be positive", abort_handler)
        normalization_scale = 1.0_real64/sqrt(norm_squared)
    end function normalization_scale

    subroutine interpolate_radial_orbital(source_large_component, source_small_component, source_radial_grid, &
        orbital_index, original_norm_squared, abort_handler)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state,           only: working_tolerance
        use radial_grid_state, only: radial_point_count, radial_grid
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        procedure(abort_input), optional :: abort_handler
        integer, intent(in) :: orbital_index
        real(real64), intent(out) :: original_norm_squared
        real(real64), intent(in) :: source_large_component(:), source_small_component(:), source_radial_grid(:)

        ! Local declarations
        integer, parameter :: maximum_stencil_size = 13
        integer :: source_grid_size
        integer :: radial_index, last_target_index, lower_bracket_index, unconverged_point_count, stencil_row, stencil_size, &
            & candidate_node_index, upper_bracket_index, search_lower_bound, search_upper_bound, nearest_unused_index, &
            table_cell_index, prior_diagonal_cell_index, preceding_table_cell_index, first_tail_index
        real(real64) :: stencil_nodes(maximum_stencil_size), node_offsets(maximum_stencil_size)
        real(real64) :: large_component_table((maximum_stencil_size*(maximum_stencil_size + 1))/2), &
            & small_component_table((maximum_stencil_size*(maximum_stencil_size + 1))/2)
        real(real64) :: target_radius, previous_large_estimate, previous_small_estimate, &
            & nearest_offset, candidate_offset, previous_node_offset, current_node_offset, &
            inverse_node_separation, large_estimate, small_estimate, large_relative_change, small_relative_change, &
            & normalization_factor
        logical :: found_candidate
        logical :: selected_nodes(size(source_radial_grid))
        integer :: table_column_index

        source_grid_size = size(source_radial_grid)
        last_target_index = interpolation_extent(source_large_component, source_small_component, source_radial_grid, &
            .true., "interpolate_radial_orbital", abort_handler)
        orbitals%large_components(1,orbital_index) = 0.0_real64
        orbitals%small_components(1,orbital_index) = 0.0_real64
        orbitals%last_grid_index(orbital_index) = last_target_index
        lower_bracket_index = 0
        unconverged_point_count = 0
        stencil_size = min(maximum_stencil_size, source_grid_size)
        do radial_index = 2, last_target_index
            target_radius = radial_grid(radial_index)
            stencil_row = 0
            previous_large_estimate = 0.0_real64
            previous_small_estimate = 0.0_real64
            do
                candidate_node_index = lower_bracket_index + 1
                if (.not.(source_radial_grid(candidate_node_index) < target_radius)) exit
                lower_bracket_index = candidate_node_index
            end do
            upper_bracket_index = candidate_node_index
            search_lower_bound = max(lower_bracket_index - stencil_size,1)
            search_upper_bound = min(upper_bracket_index + stencil_size,source_grid_size)
            selected_nodes(search_lower_bound:search_upper_bound) = .false.
            do
                stencil_row = stencil_row + 1
                search_lower_bound = max(lower_bracket_index - stencil_row + 1,1)
                search_upper_bound = min(upper_bracket_index + stencil_row - 1,source_grid_size)
                found_candidate = .false.
                do candidate_node_index = search_lower_bound, search_upper_bound
                    if (selected_nodes(candidate_node_index)) cycle
                    if (.not.found_candidate) then
                        nearest_offset = source_radial_grid(candidate_node_index) - target_radius
                        nearest_unused_index = candidate_node_index
                        found_candidate = .true.
                    else
                        candidate_offset = source_radial_grid(candidate_node_index) - target_radius
                        if (abs(candidate_offset) < abs(nearest_offset)) then
                            nearest_offset = candidate_offset
                            nearest_unused_index = candidate_node_index
                        end if
                    end if
                end do
                ! Add the same nearby node to both Aitken tables. Each diagonal gives the estimate
                ! at the target radius using all nodes selected so far.
                selected_nodes(nearest_unused_index) = .true.
                stencil_nodes(stencil_row) = source_radial_grid(nearest_unused_index)
                node_offsets(stencil_row) = nearest_offset
                do table_column_index = 1, stencil_row
                    table_cell_index = packed_triangle_index(stencil_row,table_column_index)
                    if (table_column_index == 1) then
                        large_component_table(table_cell_index) = source_large_component(nearest_unused_index)
                        small_component_table(table_cell_index) = source_small_component(nearest_unused_index)
                    else
                        prior_diagonal_cell_index = packed_triangle_index(table_column_index - 1,table_column_index - 1)
                        preceding_table_cell_index = packed_triangle_index(stencil_row,table_column_index - 1)
                        previous_node_offset = node_offsets(table_column_index-1)
                        current_node_offset = node_offsets(stencil_row)
                        inverse_node_separation = 1.0_real64/(stencil_nodes(stencil_row)-stencil_nodes(table_column_index-1))
                        large_component_table(table_cell_index) = &
                            & (large_component_table(prior_diagonal_cell_index)*current_node_offset-large_component_table &
                                (preceding_table_cell_index)* &
                            & previous_node_offset)*&
                            inverse_node_separation
                        small_component_table(table_cell_index) = &
                            & (small_component_table(prior_diagonal_cell_index)*current_node_offset-small_component_table &
                                (preceding_table_cell_index)* &
                            & previous_node_offset)*&
                            inverse_node_separation
                    end if
                end do
                prior_diagonal_cell_index = packed_triangle_index(stencil_row,stencil_row)
                large_estimate = large_component_table(prior_diagonal_cell_index)
                small_estimate = small_component_table(prior_diagonal_cell_index)
                if (large_estimate==0.0_real64 .or. small_estimate==0.0_real64) then
                    if (stencil_row < stencil_size) cycle
                else
                    large_relative_change = abs((large_estimate - previous_large_estimate)/large_estimate)
                    small_relative_change = abs((small_estimate - previous_small_estimate)/small_estimate)
                    if (.not.(small_relative_change < working_tolerance .and. large_relative_change < working_tolerance)) then
                        previous_large_estimate = large_estimate
                        previous_small_estimate = small_estimate
                        if (stencil_row < stencil_size) cycle
                        unconverged_point_count = unconverged_point_count + 1
                    end if
                end if
                orbitals%large_components(radial_index,orbital_index) = large_estimate
                orbitals%small_components(radial_index,orbital_index) = small_estimate
                exit
            end do
        end do
        first_tail_index = last_target_index + 1
        orbitals%large_components(first_tail_index:radial_point_count,orbital_index) = 0.0_real64
        orbitals%small_components(first_tail_index:radial_point_count,orbital_index) = 0.0_real64
        if (rmcdhf_debug_flags(3) .and. unconverged_point_count>0) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,&
                &"interpolate_radial_orbital: Interpolation procedure not converged to",1es20.12e3," for ",1i3," of ",1i3,&
                &" tabulation points")') working_tolerance, unconverged_point_count, &
                & last_target_index
        end if
        ! Return the norm squared before scaling both interpolated components.
        original_norm_squared = integrate_weighted_radial_overlap(orbital_index,orbital_index,0)
        normalization_factor = normalization_scale(original_norm_squared, "interpolate_radial_orbital", abort_handler)
        orbitals%large_components(:last_target_index,orbital_index) = orbitals%large_components(:last_target_index, &
            & orbital_index)*normalization_factor
        orbitals%small_components(:last_target_index,orbital_index) = orbitals%small_components(:last_target_index, &
            & orbital_index)*normalization_factor
    contains

        integer function packed_triangle_index (row_index, column_index)
            ! Arguments
            integer, intent(in) :: row_index
            integer, intent(in) :: column_index
            packed_triangle_index = (row_index*(row_index - 1))/2 + column_index
            return
        end function packed_triangle_index
    end subroutine interpolate_radial_orbital
end module radial_orbital_interpolation
