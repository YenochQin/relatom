! Copyright (c) by Andreas Stathopoulos and Charlotte F. Fischer
module davidson_solver_control
    use davidson_steps, only: davidson_state
    implicit none (type, external)

    ! Module interface
    private
    public :: control_davidson_solver
    public :: davidson_state
contains
    ! Select target roots and dispatch reverse-communication requests over the same workspace.
    recursive subroutine control_davidson_solver(state, operation_code, request_slots, matrix_order, subspace_limit, &
        constraint_count, lowest_pair_index, highest_pair_index, selected_pair_indices, initial_vector_count, &
        expansion_block_size, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
        iteration_limit, real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
        solve_high_end, iteration_count, solver_status)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use davidson_initial_subspace, only: initialize_davidson_subspace
        use davidson_iteration, only: iterate_davidson_solver
        use blas_lapack_interfaces, only: dcopy, dscal
        implicit none (type, external)

        ! Arguments
        type(davidson_state), intent(inout) :: state
        integer, intent(inout) :: operation_code
        integer, intent(in) :: matrix_order
        integer, intent(in) :: subspace_limit
        integer, intent(in) :: constraint_count
        integer, intent(inout) :: lowest_pair_index
        integer, intent(inout) :: highest_pair_index
        integer, intent(inout) :: initial_vector_count
        integer, intent(in) :: expansion_block_size
        integer  :: iteration_limit
        integer, intent(in) :: real_workspace_size
        integer, intent(in) :: integer_workspace_size
        integer, intent(inout) :: iteration_count
        integer, intent(inout) :: solver_status
        real(real64)  :: eigenvalue_tolerance
        real(real64)  :: coefficient_tolerance
        real(real64)  :: residual_tolerance
        logical, intent(inout) :: solve_high_end
        integer, intent(out) :: request_slots(7)
        integer, intent(inout), target :: selected_pair_indices(subspace_limit)
        integer, intent(inout), target :: integer_workspace(integer_workspace_size)
        real(real64), intent(inout), target :: real_workspace(real_workspace_size)

        ! Local declarations
        integer :: selection_position
        integer :: selected_pair_count, spectrum_end_pair_count, constrained_basis_start, &
            trial_basis_start, ritz_values_start, operator_product_start, projected_matrix_start, &
            lapack_packed_copy_start, ritz_coefficients_start, real_scratch_start, previous_ritz_values_start, &
            integer_scratch_start, pending_indices_start, convergence_flags_start
        request_slots = 0
        if (operation_code == 0) then
            iteration_count = 0
            solver_status = 0
            if (subspace_limit > matrix_order) solver_status = solver_status + 1
            if (subspace_limit <= 0) solver_status = solver_status + 2

            solve_high_end = .false.
            if (solver_status /= 0) return

            ! Number roots in the original ascending spectrum. A valid start selects a range.
            ! Otherwise read the explicit list up to its first nonpositive entry or the array end.
            if (lowest_pair_index <= 0 .or. lowest_pair_index > matrix_order) then
                if (selected_pair_indices(1) <= 0) then
                    solver_status = solver_status + 4
                else
                    selected_pair_count = 1
                    lowest_pair_index = selected_pair_indices(1)
                    highest_pair_index = selected_pair_indices(1)
                    do selection_position = 2, subspace_limit
                        if (selected_pair_indices(selection_position) <= 0) exit
                        lowest_pair_index = min(lowest_pair_index,selected_pair_indices(selection_position))
                        highest_pair_index = max(highest_pair_index,selected_pair_indices(selection_position))
                        selected_pair_count = selected_pair_count + 1
                    end do
                    if (highest_pair_index > matrix_order) solver_status = solver_status + 8
                end if
            else
                if (highest_pair_index > matrix_order) solver_status = solver_status + 8
                selected_pair_count = highest_pair_index - lowest_pair_index + 1
                if (selected_pair_count <= 0) solver_status = solver_status + 16
                if (selected_pair_count > subspace_limit) then
                    solver_status = solver_status + 32
                else
                    do selection_position = 1, selected_pair_count
                        selected_pair_indices(selection_position) = lowest_pair_index + selection_position - 1
                    end do
                end if
            end if

            if (solver_status /= 0) return

            spectrum_end_pair_count = highest_pair_index
            ! The span includes all roots from the nearer edge through the farthest selected root.
            ! For the high end, reflect the indices and solve for the low end of -A.
            if (int(lowest_pair_index,int64) + highest_pair_index - 1 > matrix_order) then
                solve_high_end = .true.
                spectrum_end_pair_count = matrix_order - lowest_pair_index + 1
                selection_position = 1
                if (selected_pair_count > 0) then
                    selected_pair_indices(:selected_pair_count) = matrix_order &
                        - selected_pair_indices(:selected_pair_count) + 1
                    selection_position = selected_pair_count + 1
                end if
            end if
            if (selected_pair_count > spectrum_end_pair_count) solver_status = solver_status + 64
            if (spectrum_end_pair_count > subspace_limit .or. &
                spectrum_end_pair_count == subspace_limit .and. spectrum_end_pair_count /= matrix_order) &
                solver_status = solver_status + 128
            if (expansion_block_size < 1 .or. expansion_block_size > selected_pair_count) &
                solver_status = solver_status + 256

            ! Both packed triangles and a full square of Ritz coefficients precede the scratch arrays.
            if (constraint_count < 0 .or. int(subspace_limit,int64)*matrix_order > huge(real_workspace_size)) then
                solver_status = solver_status + 512
            else if (real_workspace_size < subspace_limit*(2_int64*matrix_order + 2_int64*subspace_limit + 10) &
                + spectrum_end_pair_count + int(constraint_count,int64)*matrix_order .or. &
                integer_workspace_size < 6_int64*subspace_limit + spectrum_end_pair_count) then
                solver_status = solver_status + 512
            end if

            if (initial_vector_count > subspace_limit) then
                write (error_unit, *) "WARNING: Too many initial estimates.?"
                write (error_unit, *) "The routine needs at most:", subspace_limit
                solver_status = solver_status + 4096
            else if (initial_vector_count < spectrum_end_pair_count) then
                write (error_unit, *) "WARNING: Not enough initial estimates"
                write (error_unit, *) spectrum_end_pair_count - initial_vector_count, " Lanczos vectors will be added"
            end if

            if (solver_status /= 0) return
            state%selected_count = selected_pair_count
            state%root_span = spectrum_end_pair_count
        else
            selected_pair_count = state%selected_count
            spectrum_end_pair_count = state%root_span
        end if

        ! Only the selection and active column ranges survive a callback.
        ! Layout follows directly from this solve's fixed dimensions.
        constrained_basis_start = 1
        trial_basis_start = constrained_basis_start + matrix_order*constraint_count
        ritz_values_start = trial_basis_start + matrix_order*subspace_limit
        operator_product_start = ritz_values_start + subspace_limit
        projected_matrix_start = operator_product_start + matrix_order*subspace_limit
        lapack_packed_copy_start  = projected_matrix_start      + subspace_limit*(subspace_limit + 1)/2
        ritz_coefficients_start   = lapack_packed_copy_start  + subspace_limit*(subspace_limit + 1)/2
        real_scratch_start  = ritz_coefficients_start   + subspace_limit*subspace_limit
        previous_ritz_values_start = real_scratch_start  + 8*subspace_limit
        integer_scratch_start = 1
        pending_indices_start = integer_scratch_start + 5*subspace_limit
        convergence_flags_start = pending_indices_start + subspace_limit

        if (operation_code == 0 .or. operation_code == 2) then
            call initialize_davidson_subspace (operation_code, request_slots, matrix_order, constraint_count, &
                initial_vector_count, state%first_initial_column, state%last_initial_column, &
                spectrum_end_pair_count + 1, subspace_limit, solve_high_end, real_workspace(real_scratch_start), &
                real_workspace(constrained_basis_start), real_workspace(trial_basis_start), &
                real_workspace(operator_product_start), real_workspace(projected_matrix_start))
            ! Initialize and resume with the same work arrays. request_slots(1) is the batch size.
            ! Convert the basis and product column numbers to one-based workspace offsets.
            if (operation_code == 2) then
                request_slots(2) = trial_basis_start + (request_slots(2)-1)*matrix_order
                request_slots(3) = operator_product_start + (request_slots(3)-1)*matrix_order
                return
            end if
            iteration_count = 1
        end if

        ! The validated layout divides the caller's contiguous work arrays.
        ! All views expire with this solve. No iteration copies the basis.
        state%order = matrix_order
        state%limit = subspace_limit
        state%constraints = constraint_count
        state%initial = initial_vector_count
        state%width = expansion_block_size
        state%budget = iteration_limit
        state%high = solve_high_end
        state%energy_tol = eigenvalue_tolerance
        state%coefficient_tol = coefficient_tolerance
        state%residual_tol = residual_tolerance
        state%selected => selected_pair_indices(:selected_pair_count)
        state%basis => real_workspace(trial_basis_start:ritz_values_start-1)
        state%constrained => real_workspace(constrained_basis_start:ritz_values_start-1)
        state%values => real_workspace(ritz_values_start:operator_product_start-1)
        state%images => real_workspace(operator_product_start:projected_matrix_start-1)
        state%projected => real_workspace(projected_matrix_start:lapack_packed_copy_start-1)
        state%packed => real_workspace(lapack_packed_copy_start:ritz_coefficients_start-1)
        state%coefficients => real_workspace(ritz_coefficients_start:real_scratch_start-1)
        state%scratch => real_workspace(real_scratch_start:previous_ritz_values_start-1)
        state%previous => real_workspace(previous_ritz_values_start:previous_ritz_values_start+spectrum_end_pair_count-1)
        state%indices => integer_workspace(integer_scratch_start:pending_indices_start-1)
        state%pending => integer_workspace(pending_indices_start:convergence_flags_start-1)
        state%flags => integer_workspace(convergence_flags_start:convergence_flags_start+spectrum_end_pair_count-1)
        state%iteration = iteration_count
        state%status = solver_status
        state%operation = operation_code
        call iterate_davidson_solver(state)
        iteration_count = state%iteration
        solver_status = state%status
        operation_code = state%operation
        request_slots = state%slots
        ! Preconditioning reads the residual from the product workspace and writes a new basis vector.
        if (operation_code == 1) then
            request_slots(2) = operator_product_start + (request_slots(2)-1)*matrix_order
            request_slots(3) = trial_basis_start + (request_slots(3)-1)*matrix_order
            ! Preconditioning also needs the Ritz values, pending pair indices, norms and shifts.
            request_slots(4) = ritz_values_start
            request_slots(5) = pending_indices_start
            request_slots(6) = real_scratch_start
            request_slots(7) = real_scratch_start + subspace_limit
            return
        else if (operation_code == 3) then
            request_slots(2) = trial_basis_start + (request_slots(2)-1)*matrix_order
            request_slots(3) = operator_product_start + (request_slots(3)-1)*matrix_order
            return
        end if

        if (solver_status < 0) return
        ! After the Ritz vectors, pack energies in original coordinates, then changes and residual norms.
        if (solve_high_end) call dscal (spectrum_end_pair_count, -1.0_real64, real_workspace(ritz_values_start), 1)
        if (spectrum_end_pair_count < subspace_limit) call dcopy (spectrum_end_pair_count, real_workspace(ritz_values_start), 1, &
            real_workspace(trial_basis_start+matrix_order*spectrum_end_pair_count), 1)
        call dcopy (spectrum_end_pair_count, real_workspace(previous_ritz_values_start), 1, &
            real_workspace(trial_basis_start+(matrix_order+1)*spectrum_end_pair_count), 1)
        call dcopy (spectrum_end_pair_count, real_workspace(real_scratch_start), 1, &
            real_workspace(trial_basis_start+(matrix_order+2)*spectrum_end_pair_count), 1)
        operation_code = 0
        return
    end subroutine control_davidson_solver
end module davidson_solver_control
