module read_eol_average_options_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_eol_average_options_mpi
contains

    subroutine read_eol_average_options_mpi(block_labels)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use scf_policy, only: choice_length, option_names, read_scf_policy, configure_scf_policy, &
            initial_extra_updates, write_scf_policy
        use mpi_state, only: mpi_character
        use grasp_parameters,    only: max_orbitals
        use transition_block_indices, only: level_block_indices
        use scf_damping_factors, only: mixing_damping_factors, orbital_damping_factors
        use atomic_calculation_state, only: resize_requested_levels, &
            level_average_weights, requested_level_indices, selected_level_count, &
            maximum_scf_iterations, orbital_updates_per_scf_iteration, minimum_radial_solver_iterations, requested_level_weights
        use calculation_input_defaults, only: nondefault_options_flag
        use fixed_orbital_flags, only: is_orbital_fixed, fixed_orbital_count
        use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, highest_selected_level_by_block, &
            symmetry_block_count
        use orbital_inversion_flags, only: suppress_radial_inversion
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use orbital_csf_basis, only: max_orbitals, orbital_count
        use scf_orbital_order, only: orbital_update_order
        use correlation_orbital_flags, only: is_correlation_orbital
        use scf_iteration_state, only: orbital_self_consistency_errors, radial_solution_methods
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_rank
        use solver_dimensions, only: mcdhf_mpi_policy
        use block_level_selection, only: read_block_level_selection
        use mpi_io_errors, only: abort_input_mpi

        ! Procedure interfaces
        use read_eol_level_weights_interface, only: read_eol_level_weights
        use print_scf_results_interface, only: print_scf_results

        ! Module dependencies
        use subshell_label_selection, only: select_subshell_labels
        implicit none (type, external)

        ! Arguments
        character  :: block_labels(*)*8

        ! Local declarations
        integer :: storage_status, invalid_policy
        character(choice_length) :: choices(3)
        integer :: selected_subshell_index
        integer  :: selected_orbital_indices(max_orbitals)
        integer :: orbital_order_index, selected_subshell_count, varied_orbital_order_index, selected_orbital_index, &
            & selected_level_offset, symmetry_block_index, level_index

        if (mpi_rank == 0) call read_scf_policy(choices)
        call mpi_bcast(choices, size(choices)*choice_length, mpi_character, 0, mpi_comm_world, mpi_error_code)
        call configure_scf_policy(choices,invalid_policy)
        if (invalid_policy /= 0) then
            if (mpi_rank == 0) then
                write(output_unit,'(2a)') "Invalid SCF policy ",trim(option_names(invalid_policy))
                flush(output_unit)
            end if
            call abort_input_mpi()
        end if

        ! Allocate the selection arrays for each symmetry block.

        allocate(highest_selected_level_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_eol_average_options_mpi: cannot allocate highest_selected_level_by_block"
        allocate(eigenvector_counts_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_eol_average_options_mpi: cannot allocate eigenvector_counts_by_block"


        if (mpi_rank == 0) then
            call read_block_level_selection (block_labels, abort_input_mpi, mcdhf=mcdhf_mpi_policy)
        end if

        call mpi_bcast (selected_level_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast (eigenvector_counts_by_block(:symmetry_block_count), symmetry_block_count, mpi_integer, 0,            &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (highest_selected_level_by_block(:symmetry_block_count), symmetry_block_count, mpi_integer, 0,          &
            mpi_comm_world, mpi_error_code)

        if (selected_level_count /= 0) then
            if (mpi_rank /=  0) then
                call resize_requested_levels(selected_level_count, 0)
            end if

            call mpi_bcast (requested_level_indices(:selected_level_count), selected_level_count, mpi_integer, 0,         &
                mpi_comm_world, mpi_error_code)
        end if

        ! Allocate the storage for and set the weights
        allocate(requested_level_weights(selected_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_eol_average_options_mpi: cannot allocate requested_level_weights"

        if (mpi_rank == 0) then
            call read_eol_level_weights (nondefault_options_flag, selected_level_count, requested_level_weights)
        end if
        call mpi_bcast (requested_level_weights(:selected_level_count), selected_level_count, mpi_double_precision, 0,  &
            mpi_comm_world, mpi_error_code)
        ! Eigenvector damping
        allocate(mixing_damping_factors(selected_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_eol_average_options_mpi: cannot allocate mixing_damping_factors"
        mixing_damping_factors(:selected_level_count) = 0.0_real64
        ! Print the list of all subshells
        if (mpi_rank == 0) then
            write (output_unit, *) "Radial functions"
            call print_scf_results
        end if
        ! Select the varied orbitals and keep all other orbitals fixed.
        is_orbital_fixed(:orbital_count) = .true.

        if (mpi_rank == 0) then
            write (output_unit, *) "Enter orbitals to be varied (Updating order)"
            call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
        end if
        call mpi_bcast (selected_subshell_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        if (selected_subshell_count > 0) call mpi_bcast (selected_orbital_indices(:selected_subshell_count), &
            & selected_subshell_count, mpi_integer, 0,  &
            mpi_comm_world, mpi_error_code)

        is_orbital_fixed(selected_orbital_indices(:selected_subshell_count)) = .false.
        ! Initialize the varied orbitals with a large self-consistency error.
        orbital_self_consistency_errors(selected_orbital_indices(:selected_subshell_count)) = 1.0e20_real64
        fixed_orbital_count = orbital_count - selected_subshell_count
        if (fixed_orbital_count == orbital_count) then
            if(mpi_rank == 0)                                                 &
                write (output_unit,*)"All radial wavefunctions are fixed. Performing CI calculations with RCI."
        end if

        ! Determine orbital updating order

        varied_orbital_order_index = 0
        do orbital_order_index = 1, orbital_count
            orbital_update_order(orbital_order_index) = orbital_order_index
            if (is_orbital_fixed(orbital_order_index)) cycle
            varied_orbital_order_index = varied_orbital_order_index + 1
            orbital_update_order(orbital_order_index) = selected_orbital_indices(varied_orbital_order_index)
        end do
        ! Classify the varied orbitals as spectroscopic or correlation orbitals.
        is_correlation_orbital(:orbital_count) = .true.

        if (mpi_rank == 0) then
            write (output_unit, *) "Which of these are spectroscopic orbitals?"
            call select_subshell_labels (selected_orbital_indices, selected_subshell_count)
        end if
        call mpi_bcast (selected_subshell_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        if (selected_subshell_count > 0) then
            call mpi_bcast (selected_orbital_indices(:selected_subshell_count), selected_subshell_count, mpi_integer, &
                & 0,            &
                mpi_comm_world, mpi_error_code)
            do selected_subshell_index = 1, selected_subshell_count
                selected_orbital_index = selected_orbital_indices(selected_subshell_index)
                if (is_orbital_fixed(selected_orbital_index)) cycle
                radial_solution_methods(selected_orbital_index) = 1
                suppress_radial_inversion(selected_orbital_index) = .false.
                orbital_damping_factors(selected_orbital_index) = 0.0_real64
                is_correlation_orbital(selected_orbital_index) = .false.
            end do
        end if

        orbital_updates_per_scf_iteration = initial_extra_updates(orbital_count-fixed_orbital_count, &
            any(.not.is_orbital_fixed(:orbital_count) .and. is_correlation_orbital(:orbital_count)))
        if (mpi_rank == 0) call write_scf_policy()
        maximum_scf_iterations = 24
        minimum_radial_solver_iterations = 3
        enforce_orbital_orthogonality = .true.
        ! Allocate the level weights used to form the average.
        allocate(level_average_weights(selected_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_eol_average_options_mpi: cannot allocate level_average_weights"
        ! Map each requested level to its symmetry block.
        allocate(level_block_indices(selected_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_eol_average_options_mpi: cannot allocate level_block_indices"
        selected_level_offset = 0
        do symmetry_block_index = 1, symmetry_block_count
            do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)
                level_block_indices(level_index+selected_level_offset) = symmetry_block_index
            end do
            selected_level_offset = selected_level_offset + eigenvector_counts_by_block(symmetry_block_index)
        end do
        if (selected_level_offset /= selected_level_count) error stop "read_eol_average_options_mpi: selected level count mismatch"

        return
    end subroutine read_eol_average_options_mpi
end module read_eol_average_options_mpi_interface
