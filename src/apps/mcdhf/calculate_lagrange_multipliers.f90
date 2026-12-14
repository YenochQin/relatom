! Compute the multipliers for the orbital orthogonality constraints.
module calculate_lagrange_multipliers_interface
    ! Module dependencies
    use one_electron_radial_integral, only: integrate_one_electron_radial
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_lagrange_multipliers
contains

    ! Build the constrained orbital pairs on the first call and update their multipliers on every call.
    subroutine calculate_lagrange_multipliers(extended_optimal_level)
        use scf_iteration_state, only: first_multiplier_call
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: orbital_index_radix
        use scf_orbital_order, only: orbital_update_order
        use closed_core_subshells, only: closed_core_subshell_count
        use atomic_calculation_state, only: working_tolerance, max_radial_points, speed_of_light_au
        use fixed_orbital_flags, only: is_orbital_fixed
        use radial_grid_state, only: radial_point_count, radial_derivative_over_radius
        use orbital_lagrange_multipliers, only: lagrange_multiplier_values, lagrange_orbital_pair_labels, lagrange_multiplier_count
        use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n, orbital_symmetry_labels, orbital_two_j
        use serial_mpi_context, only: mpi_rank
        use scf_radial_potentials, only: orbital_y_potential, large_exchange_source, small_exchange_source
        use scf_iteration_state, only: orbital_occupation_weights
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: orbitals => current_radial_orbitals

        ! Procedure interfaces
        use assemble_orbital_potential_coefficients_interface, only: assemble_orbital_potential_coefficients
        use build_direct_radial_potential_interface, only: build_direct_radial_potential
        use build_exchange_radial_potential_interface, only: build_exchange_radial_potential
        use apply_off_diagonal_integrals_interface, only: apply_off_diagonal_integrals

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        logical  :: extended_optimal_level

        ! Local constants
        real(real64), parameter :: relative_occupation_difference_threshold = 1.0e-1_real64

        ! Local declarations
        integer :: storage_status
        integer :: earlier_update_orbital_index
        integer :: pair_setup_pass, earlier_update_position, multiplier_index, later_orbital_kappa, &
            & later_update_position, later_update_orbital_index, packed_orbital_pair_label, &
            & reported_second_orbital_index, reported_first_orbital_index, previous_first_orbital_index, &
            & previous_second_orbital_index, second_constrained_orbital_index, first_constrained_orbital_index, radial_grid_index
        real(real64) :: first_orbital_direct_potential(max_radial_points), &
            & second_orbital_direct_potential(max_radial_points), &
            & first_orbital_large_exchange_source(max_radial_points), second_orbital_large_exchange_source(max_radial_points), &
            first_orbital_small_exchange_source(max_radial_points), second_orbital_small_exchange_source(max_radial_points)
        real(real64) :: full_occupation_tolerance, first_orbital_occupation, second_orbital_occupation, &
            & potential_matrix_element, one_electron_radial_integral, &
            & relative_occupation_difference, inverse_occupation_difference, inverse_occupation_sum
        logical :: earlier_orbital_is_fully_occupied, later_orbital_is_fully_occupied, &
            & earlier_orbital_is_varied, later_orbital_is_varied


        if (first_multiplier_call) then

            ! Count constrained pairs first, then allocate and fill the packed orbital-pair labels.

            ! Set the tolerance for identifying a fully occupied subshell.
            full_occupation_tolerance = working_tolerance*0.01_real64
            do pair_setup_pass = 1, 2
                lagrange_multiplier_count = 0
                do later_update_position = closed_core_subshell_count+1, orbital_count
                    later_update_orbital_index = orbital_update_order(later_update_position)
                    later_orbital_kappa = orbital_kappa(later_update_orbital_index)
                    later_orbital_is_varied = .not. is_orbital_fixed(later_update_orbital_index)
                    later_orbital_is_fully_occupied = abs ( orbital_occupation_weights(later_update_orbital_index)- &
                        & real(orbital_two_j(later_update_orbital_index)+1, kind=real64) ) < full_occupation_tolerance
                    do earlier_update_position = 1, later_update_position-1
                        earlier_update_orbital_index = orbital_update_order(earlier_update_position)
                        earlier_orbital_is_varied = .not. is_orbital_fixed(earlier_update_orbital_index)
                        earlier_orbital_is_fully_occupied = &
                            & abs ( orbital_occupation_weights(earlier_update_orbital_index)- &
                            & real(orbital_two_j(earlier_update_orbital_index)+1, kind=real64) ) < full_occupation_tolerance
                        if  (orbital_kappa(earlier_update_orbital_index) == later_orbital_kappa) then
                            if  (earlier_orbital_is_varied  .or. later_orbital_is_varied ) then
                                ! Two varied, fully occupied orbitals need no multiplier for this pair.
                                if (.not. ((earlier_orbital_is_varied .and. later_orbital_is_varied) .and. &
                                    & (earlier_orbital_is_fully_occupied .and. later_orbital_is_fully_occupied))) then
                                    lagrange_multiplier_count = lagrange_multiplier_count + 1
                                    ! Pack the two orbital indices on the second pass.
                                    if (pair_setup_pass == 2) lagrange_orbital_pair_labels(lagrange_multiplier_count) = &
                                        & earlier_update_orbital_index + &
                                        orbital_index_radix * later_update_orbital_index
                                end if
                            end if
                        end if
                    end do
                end do

                if (pair_setup_pass==1 .and. lagrange_multiplier_count>0) then
                    allocate(lagrange_multiplier_values(lagrange_multiplier_count), stat=storage_status)
                    if (storage_status /= 0) error stop "calculate_lagrange_multipliers: cannot allocate lagrange_multiplier_values"
                    allocate(lagrange_orbital_pair_labels(lagrange_multiplier_count), stat=storage_status)
                    if (storage_status /= 0) &
                        error stop "calculate_lagrange_multipliers: cannot allocate lagrange_orbital_pair_labels"
                else
                    exit
                end if
            end do

            ! Print information about Lagrange multipliers

            if (mpi_rank == 0) then
                if (lagrange_multiplier_count == 0) then
                    write (output_unit, '(/,"Lagrange multipliers are not required")')
                else
                    write (output_unit, '(/,"Include Lagrange multipliers between:"/)')
                    do multiplier_index = 1, lagrange_multiplier_count
                        ! Decode index ***
                        packed_orbital_pair_label = lagrange_orbital_pair_labels(multiplier_index)
                        reported_second_orbital_index = packed_orbital_pair_label/orbital_index_radix
                        reported_first_orbital_index = packed_orbital_pair_label - orbital_index_radix*reported_second_orbital_index
                        write (output_unit, '(13x,2(2x,1i2,1a2))') &
                            orbital_principal_n(reported_first_orbital_index), &
                                & orbital_symmetry_labels(reported_first_orbital_index), &
                                & orbital_principal_n(reported_second_orbital_index), &
                            & orbital_symmetry_labels(reported_second_orbital_index)
                    end do
                end if
            end if
            first_multiplier_call = .false.
        end if

        ! Lagrange multipliers need to be computed also on the first call

        if (lagrange_multiplier_count == 0) return
        if (mpi_rank == 0) write (output_unit, '(/,"Lagrange multipliers:"/)')
        previous_first_orbital_index = 0
        previous_second_orbital_index = 0

        do multiplier_index = 1, lagrange_multiplier_count
            ! Decode index ***
            packed_orbital_pair_label = lagrange_orbital_pair_labels(multiplier_index)
            second_constrained_orbital_index = packed_orbital_pair_label/orbital_index_radix
            first_constrained_orbital_index = packed_orbital_pair_label - orbital_index_radix*second_constrained_orbital_index
            if (first_constrained_orbital_index /= previous_first_orbital_index) then
                first_orbital_occupation = orbital_occupation_weights(first_constrained_orbital_index)
                call assemble_orbital_potential_coefficients (extended_optimal_level, first_constrained_orbital_index)
                call build_direct_radial_potential (first_constrained_orbital_index)
                call build_exchange_radial_potential (first_constrained_orbital_index)
                call apply_off_diagonal_integrals
                first_orbital_direct_potential(:radial_point_count) = orbital_y_potential(:radial_point_count)
                first_orbital_large_exchange_source(:radial_point_count) = large_exchange_source(:radial_point_count)
                first_orbital_small_exchange_source(:radial_point_count) = small_exchange_source(:radial_point_count)
                previous_first_orbital_index = first_constrained_orbital_index
            end if
            if (second_constrained_orbital_index /= previous_second_orbital_index) then
                second_orbital_occupation = orbital_occupation_weights(second_constrained_orbital_index)
                call assemble_orbital_potential_coefficients (extended_optimal_level, second_constrained_orbital_index)
                call build_direct_radial_potential (second_constrained_orbital_index)
                call build_exchange_radial_potential (second_constrained_orbital_index)
                call apply_off_diagonal_integrals
                second_orbital_direct_potential(:radial_point_count) = orbital_y_potential(:radial_point_count)
                second_orbital_large_exchange_source(:radial_point_count) = large_exchange_source(:radial_point_count)
                second_orbital_small_exchange_source(:radial_point_count) = small_exchange_source(:radial_point_count)
                previous_second_orbital_index = second_constrained_orbital_index
            end if
            integration_last_index = max(orbitals%last_grid_index(first_constrained_orbital_index), &
                & orbitals%last_grid_index(second_constrained_orbital_index))
            if (is_orbital_fixed(second_constrained_orbital_index)) then
                radial_workspace_a(1) = 0.0_real64
                do radial_grid_index = 2, integration_last_index
                    radial_workspace_a(radial_grid_index) = &
                        & radial_derivative_over_radius(radial_grid_index)*((orbitals%large_components(radial_grid_index, &
                        & second_constrained_orbital_index)*first_orbital_small_exchange_source(radial_grid_index) &
                        & -orbitals%small_components(radial_grid_index, &
                            & second_constrained_orbital_index)*first_orbital_large_exchange_source(radial_grid_index)) &
                            & *speed_of_light_au+       &
                        (orbitals%large_components(radial_grid_index, &
                            & second_constrained_orbital_index)*orbitals%large_components(radial_grid_index, &
                            & first_constrained_orbital_index)+orbitals%small_components(radial_grid_index, &
                            & second_constrained_orbital_index) &
                        & *orbitals%small_components(radial_grid_index, &
                            & first_constrained_orbital_index))*first_orbital_direct_potential(radial_grid_index))
                end do

                call integrate_radial_grid (potential_matrix_element)
                one_electron_radial_integral = integrate_one_electron_radial(second_constrained_orbital_index, &
                    & first_constrained_orbital_index,1)
                lagrange_multiplier_values(multiplier_index) = (potential_matrix_element - &
                    & one_electron_radial_integral)*first_orbital_occupation


            else if (is_orbital_fixed(first_constrained_orbital_index)) then
                radial_workspace_a(1) = 0.0_real64
                do radial_grid_index = 2, integration_last_index
                    radial_workspace_a(radial_grid_index) = &
                        & radial_derivative_over_radius(radial_grid_index)*((orbitals%large_components(radial_grid_index, &
                        & first_constrained_orbital_index)*second_orbital_small_exchange_source(radial_grid_index) &
                        & -orbitals%small_components(radial_grid_index, &
                            & first_constrained_orbital_index)*second_orbital_large_exchange_source(radial_grid_index)) &
                            & *speed_of_light_au+      &
                        (orbitals%large_components(radial_grid_index, &
                            & first_constrained_orbital_index)*orbitals%large_components(radial_grid_index, &
                            & second_constrained_orbital_index)+orbitals%small_components(radial_grid_index, &
                            & first_constrained_orbital_index) &
                        & *orbitals%small_components(radial_grid_index, &
                            & second_constrained_orbital_index))*second_orbital_direct_potential(radial_grid_index))
                end do

                call integrate_radial_grid (potential_matrix_element)

                one_electron_radial_integral = integrate_one_electron_radial(first_constrained_orbital_index, &
                    & second_constrained_orbital_index,1)
                lagrange_multiplier_values(multiplier_index) = (potential_matrix_element - &
                    & one_electron_radial_integral)*second_orbital_occupation

            else

                relative_occupation_difference = abs((first_orbital_occupation - &
                    & second_orbital_occupation)/max(first_orbital_occupation,second_orbital_occupation))

                if (relative_occupation_difference > relative_occupation_difference_threshold) then
                    inverse_occupation_difference = 1.0_real64/first_orbital_occupation - 1.0_real64/second_orbital_occupation
                    radial_workspace_a(1) = 0.0_real64
                    do radial_grid_index = 2, integration_last_index
                        radial_workspace_a(radial_grid_index) = &
                            & radial_derivative_over_radius(radial_grid_index)*((orbitals%large_components( &
                            & radial_grid_index, &
                            & second_constrained_orbital_index)*first_orbital_small_exchange_source(radial_grid_index) &
                            & -orbitals%small_components(radial_grid_index, &
                                & second_constrained_orbital_index)*first_orbital_large_exchange_source( &
                                & radial_grid_index)          &
                            -orbitals%large_components(radial_grid_index, &
                                & first_constrained_orbital_index)*second_orbital_small_exchange_source( &
                                & radial_grid_index)+orbitals%small_components(radial_grid_index, &
                                & first_constrained_orbital_index)*second_orbital_large_exchange_source(radial_grid_index))* &
                            & speed_of_light_au       &
                            +(first_orbital_direct_potential(radial_grid_index)- &
                                & second_orbital_direct_potential(radial_grid_index))*(orbitals%large_components( &
                                & radial_grid_index, &
                                & second_constrained_orbital_index)*orbitals%large_components(radial_grid_index, &
                                & first_constrained_orbital_index)+ &
                            & orbitals%small_components(radial_grid_index, &
                                & second_constrained_orbital_index)*orbitals%small_components(radial_grid_index, &
                                & first_constrained_orbital_index)))
                    end do

                    call integrate_radial_grid (potential_matrix_element)
                    lagrange_multiplier_values(multiplier_index) = potential_matrix_element/inverse_occupation_difference

                else

                    inverse_occupation_sum = 1.0_real64/first_orbital_occupation + 1.0_real64/second_orbital_occupation

                    radial_workspace_a(1) = 0.0_real64
                    do radial_grid_index = 2, integration_last_index
                        radial_workspace_a(radial_grid_index) = &
                            & radial_derivative_over_radius(radial_grid_index)*((orbitals%large_components( &
                            & radial_grid_index, &
                            & second_constrained_orbital_index)*first_orbital_small_exchange_source(radial_grid_index) &
                            & -orbitals%small_components(radial_grid_index, &
                                & second_constrained_orbital_index)*first_orbital_large_exchange_source(radial_grid_index)         &
                            +orbitals%large_components(radial_grid_index, &
                                & first_constrained_orbital_index)*second_orbital_small_exchange_source( &
                                & radial_grid_index)-orbitals%small_components(radial_grid_index, &
                                & first_constrained_orbital_index)*second_orbital_large_exchange_source(radial_grid_index))* &
                            & speed_of_light_au      &
                            +(first_orbital_direct_potential(radial_grid_index)+ &
                                & second_orbital_direct_potential(radial_grid_index))*(orbitals%large_components( &
                                & radial_grid_index, &
                                & second_constrained_orbital_index)*orbitals%large_components(radial_grid_index, &
                                & first_constrained_orbital_index)+ &
                            & orbitals%small_components(radial_grid_index, &
                                & second_constrained_orbital_index)*orbitals%small_components(radial_grid_index, &
                                & first_constrained_orbital_index)))
                    end do

                    call integrate_radial_grid (potential_matrix_element)
                    one_electron_radial_integral = integrate_one_electron_radial(second_constrained_orbital_index, &
                        & first_constrained_orbital_index,1)
                    lagrange_multiplier_values(multiplier_index) = (potential_matrix_element - &
                        & 2.0_real64*one_electron_radial_integral)/inverse_occupation_sum

                end if
            end if

            write (output_unit, '(13x,2(2x,1i2,1a2),2x,es17.9e3)') &
                orbital_principal_n(first_constrained_orbital_index), &
                    & orbital_symmetry_labels(first_constrained_orbital_index), &
                    & orbital_principal_n(second_constrained_orbital_index), &
                & orbital_symmetry_labels(second_constrained_orbital_index), lagrange_multiplier_values(multiplier_index)

        end do

        return
    end subroutine calculate_lagrange_multipliers
end module calculate_lagrange_multipliers_interface
