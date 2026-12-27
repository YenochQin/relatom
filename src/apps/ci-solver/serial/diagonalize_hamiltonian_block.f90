! Solve for the requested eigenpairs of a Hamiltonian symmetry block.
module diagonalize_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: diagonalize_hamiltonian_block
contains

    ! Use the stored energy shift directly for a one-CSF block. Use LAPACK for small blocks.
    ! Larger blocks use Davidson with a storage mode chosen from the matrix size.
    subroutine diagonalize_hamiltonian_block(block_two_j_plus_one, block_parity_sign, options, &
        & in_memory_storage_word_limit,block_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use ci_storage_plan, only: ci_choice,choose_ci_storage,report_ci_storage,ci_timer
        use solver_memory, only: eigensolver_plan, check_serial_solver, ci_direct, ci_disk, local_packed_count
        use solver_dimensions, only: davidson_options, davidson_workspace_size
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use rci_restart_records, only: read_matrix_header, read_matrix_row
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
            matrix_partner_indices
        use orbital_csf_basis, only: csf_count
        use selected_level_indices, only: active_level_indices, active_level_count, highest_active_level_index
        use ci_restart_units, only: restart_matrix_unit

        ! Module dependencies
        use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix

        ! Procedure interfaces
        use multiply_restart_hamiltonian_interface, only: multiply_restart_hamiltonian

        ! Procedure interfaces
        use initialize_sparse_eigenvectors_interface, only: initialize_sparse_eigenvectors

        ! Module dependencies
        use davidson_eigensolver, only: davidson_matrix_vector_operator, solve_davidson_eigenpairs
        use sparse_eigensolver_initial_basis, only: estimate_sparse_initial_basis, solve_serial_packed

        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dlamch
        implicit none (type, external)

        ! Arguments
        integer, intent(out) :: block_two_j_plus_one
        integer, intent(out) :: block_parity_sign

        type(davidson_options), intent(in) :: options
        integer, intent(in) :: in_memory_storage_word_limit
        integer, optional, intent(in) :: block_index

        ! Local declarations
        integer :: storage_status, initial_order, block_number
        integer(int64) :: matrix_offset
        procedure(davidson_matrix_vector_operator), pointer :: multiply
        type(ci_choice) :: choice
        type(ci_timer) :: timer
        integer :: mpi_rank, mpi_process_count, matrix_row_index, packed_element_count, &
            selected_position, stored_entry_count, stored_entry_index, first_requested_root_index, &
                & computed_root_count, source_position, matrix_storage_mode, &
                & subspace_limit, &
            real_workspace_size, integer_workspace_size, iteration_limit, expansion_block_size, eigenvalue_offset, &
                & lowest_pair_index, &
            highest_pair_index, initial_vector_count, iteration_count, matrix_vector_product_count, davidson_status, &
                & level_index, dominant_csf_index
        integer :: selected_level_index
        integer :: component_csf_index
        real(real64) :: eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
                & dominant_amplitude_magnitude, &
            & amplitude_magnitude, absolute_eigenvalue_tolerance

        logical :: solve_high_end, use_restart_storage
        real(real64), pointer :: real_workspace(:), matrix_diagonal(:)
        integer, pointer :: integer_workspace(:), selected_pair_indices(:)
        absolute_eigenvalue_tolerance = 2*dlamch("S")
        mpi_rank = 0
        mpi_process_count = 1

        ! Reject impossible column offsets before revisiting records or allocating matrix storage.
        initial_order = options%initial_order(csf_count)
        if (highest_active_level_index < 1 .or. highest_active_level_index > initial_order) &
            error stop "Invalid CI initial root interval"
        block_number = 1
        if (present(block_index)) block_number = block_index
        first_requested_root_index = 1
        choice = choose_ci_storage(csf_count,options%direct_diagonalization_limit,stored_matrix_element_count, &
            in_memory_storage_word_limit,.false.,1)
        matrix_storage_mode = choice%storage
        if (matrix_storage_mode < 0) error stop "CI sparse size overflow"
        if (matrix_storage_mode == ci_direct) first_requested_root_index = minval(active_level_indices(:active_level_count))
        computed_root_count = highest_active_level_index-first_requested_root_index+1
        subspace_limit = options%subspace_limit(csf_count,computed_root_count)
        real_workspace_size = davidson_workspace_size(csf_count,computed_root_count,subspace_limit)
        if (real_workspace_size == 0) error stop "CI Davidson workspace offsets overflow"
        call report_ci_storage(choice,block_number,csf_count,mpi_rank,mpi_process_count,stored_matrix_element_count, &
            computed_root_count,active_level_count,options,.false.)
        call check_serial_solver(eigensolver_plan(csf_count,computed_root_count,active_level_count,matrix_storage_mode, &
            stored_matrix_element_count,options,.false.,.true.,.false.,.false.,.true.),block_number)
        call timer%start(block_number,mpi_rank)
        if (csf_count == 1) then
            write (summary_output_unit, *) "Trivial eigenvalue problem."

            ! The one-CSF state has unit amplitude and zero energy relative to the block shift.

            allocate(shifted_eigenvalues(1))
            allocate(csf_mixing_coefficients(1))
            shifted_eigenvalues(1) = 0.0_real64
            csf_mixing_coefficients(1) = 1.0_real64

        else
            if (matrix_storage_mode == ci_direct) then
                packed_element_count = int(local_packed_count(csf_count,0,1))
                if (mpi_rank == 0) then
                    write (output_unit, *) &
                        "LAPACK routine DSPEVX selected for eigenvalue problem."
                    write (summary_output_unit, *) &
                        "LAPACK routine DSPEVX selected for eigenvalue problem."
                end if

                ! Allocate packed triangular storage for LAPACK.

                allocate(hamiltonian_values(packed_element_count))
                hamiltonian_values(:packed_element_count) = 0.0_real64


                allocate(real_workspace(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
                allocate(matrix_partner_indices(csf_count))
                call read_matrix_header(restart_matrix_unit, csf_count, mpi_rank, mpi_process_count)

                do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                    matrix_offset = int(matrix_row_index,int64)*(matrix_row_index - 1)/2
                    call read_matrix_row(restart_matrix_unit, matrix_row_index, stored_entry_count, &
                        real_workspace, matrix_partner_indices)
                    ! Each stored row ends with its diagonal entry.
                    do stored_entry_index = 1, stored_entry_count - 1
                        hamiltonian_values(matrix_offset+matrix_partner_indices(stored_entry_index)) = &
                            & real_workspace(stored_entry_index)
                    end do
                    hamiltonian_values(matrix_offset+matrix_partner_indices(stored_entry_count)) = &
                        real_workspace(stored_entry_count) - hamiltonian_energy_shift

                end do

                if (associated(real_workspace)) then
                    deallocate(real_workspace)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: real_workspace is not allocated"
                end if
                deallocate(matrix_partner_indices)

                ! Solve for the interval from the lowest to the highest requested eigenpair.

                allocate(real_workspace(real_workspace_size),stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate direct results"
                call timer%mark("load")
                call solve_serial_packed(hamiltonian_values,csf_count,csf_count,first_requested_root_index, &
                    computed_root_count,absolute_eigenvalue_tolerance,real_workspace)
                call timer%mark("direct")
                deallocate(hamiltonian_values)
            else
                write (summary_output_unit,*)"solve_davidson_eigenpairs routine selected for eigenvalue problem;"

                allocate(matrix_diagonal(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate matrix_diagonal"
                use_restart_storage = matrix_storage_mode == ci_disk
                if (use_restart_storage) then
                    write (summary_output_unit, *) " matrix stored on disc;"
                    multiply => multiply_restart_hamiltonian
                else
                    multiply => multiply_sparse_symmetric_matrix
                    ! Read the restart rows into sparse storage.
                    if (mpi_rank == 0) write (summary_output_unit, *) &
                        " matrix stored in sparse representation in core;"

                    allocate(hamiltonian_values(stored_matrix_element_count))
                    allocate(matrix_partner_indices(stored_matrix_element_count))
                    allocate(stored_segment_end_offsets(0:csf_count))
                    matrix_offset = 0_int64
                    stored_segment_end_offsets = 0_int64

                    call read_matrix_header(restart_matrix_unit, csf_count, mpi_rank, mpi_process_count)
                    do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                        call read_matrix_row(restart_matrix_unit, matrix_row_index, stored_entry_count, &
                            hamiltonian_values(matrix_offset+1:), matrix_partner_indices(matrix_offset+1:))
                        matrix_offset = matrix_offset + stored_entry_count
                        hamiltonian_values(matrix_offset) = hamiltonian_values(matrix_offset) - hamiltonian_energy_shift
                        matrix_diagonal(matrix_row_index) = hamiltonian_values(matrix_offset)
                        stored_segment_end_offsets(matrix_row_index) = matrix_offset
                    end do
                    if (matrix_offset /= stored_matrix_element_count) error stop "Incomplete CI sparse storage"
                end if
                allocate(real_workspace(real_workspace_size), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
                integer_workspace_size = 6*subspace_limit + highest_active_level_index
                allocate(integer_workspace(integer_workspace_size), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate integer_workspace"
                eigenvalue_tolerance = options%eigenvalue_tolerance
                coefficient_tolerance = options%coefficient_tolerance
                residual_tolerance = options%residual_tolerance

                iteration_limit = options%ci_iteration_limit(csf_count,highest_active_level_index)
                allocate(selected_pair_indices(subspace_limit), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate selected_pair_indices"

                ! Compute the eigenpairs in each block

                expansion_block_size = options%expansion_width(computed_root_count,use_restart_storage)
                call options%report_block(csf_count,computed_root_count,subspace_limit,expansion_block_size,iteration_limit)

                lowest_pair_index = 1
                highest_pair_index = computed_root_count
                initial_vector_count = computed_root_count
                call timer%mark(merge("workspace","load     ",use_restart_storage))
                if (use_restart_storage) then
                    write (output_unit, *) " Initializing eigenvectors from the sparse matrix on disk"
                    call initialize_sparse_eigenvectors(initial_order,csf_count,mpi_rank,mpi_process_count, &
                        initial_vector_count,real_workspace,restart_matrix_unit,hamiltonian_energy_shift,matrix_diagonal)
                    call timer%mark("disk_load_and_guess")
                else
                    write (output_unit, *) " Initializing eigenvectors from the sparse matrix in memory"
                    call estimate_sparse_initial_basis(initial_order,csf_count,initial_vector_count, &
                        real_workspace,hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices)
                    call timer%mark("guess")
                end if
                call solve_davidson_eigenpairs(multiply,csf_count,subspace_limit,matrix_diagonal, &
                    lowest_pair_index,highest_pair_index,selected_pair_indices,initial_vector_count, &
                    expansion_block_size,eigenvalue_tolerance,coefficient_tolerance,residual_tolerance, &
                    iteration_limit,real_workspace,real_workspace_size,integer_workspace,integer_workspace_size, &
                    solve_high_end,iteration_count,matrix_vector_product_count,davidson_status,report_residuals=.true.)
                call timer%mark("davidson")
                if (.not. use_restart_storage) deallocate(hamiltonian_values,matrix_partner_indices,stored_segment_end_offsets)
                if (associated(matrix_diagonal)) then
                    deallocate(matrix_diagonal)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: matrix_diagonal is not allocated"
                end if
                if (associated(integer_workspace)) then
                    deallocate(integer_workspace)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: integer_workspace is not allocated"
                end if
                if (associated(selected_pair_indices)) then
                    deallocate(selected_pair_indices)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: selected_pair_indices is not allocated"
                end if

                write (summary_output_unit, *) " ", iteration_count, " iterations;"
                write (summary_output_unit, *) " ", matrix_vector_product_count, " matrix-vector multiplies."

                if (davidson_status /= 0) then
                    write(error_unit, '(a,i0)') "Davidson failed, davidson_status = ", davidson_status
                    stop 1, quiet=.true.
                end if

            end if

            ! Both solvers return an ordered span. Gather by original root number
            ! without overwriting the source columns, including for full permutations.
            eigenvalue_offset = csf_count*computed_root_count
            allocate(shifted_eigenvalues(active_level_count))
            allocate(csf_mixing_coefficients(int(csf_count,int64)*active_level_count))
            do selected_level_index = 1, active_level_count
                source_position = active_level_indices(selected_level_index)-first_requested_root_index
                shifted_eigenvalues(selected_level_index) = real_workspace(eigenvalue_offset+source_position+1)
                source_position = source_position*csf_count
                selected_position = (selected_level_index-1)*csf_count
                csf_mixing_coefficients(selected_position+1:selected_position+csf_count) = &
                    real_workspace(source_position+1:source_position+csf_count)
            end do
            deallocate(real_workspace)
        end if

        ! Use the dominant CSF to assign symmetry and fix the sign of each eigenvector.
        do level_index = 1, active_level_count

            ! Find the dominant component of each eigenvector

            selected_position = (level_index - 1)*csf_count

            dominant_amplitude_magnitude = 0.0_real64
            do component_csf_index = 1, csf_count
                amplitude_magnitude = abs(csf_mixing_coefficients(component_csf_index+selected_position))
                if (amplitude_magnitude <= dominant_amplitude_magnitude) cycle
                dominant_amplitude_magnitude = amplitude_magnitude
                dominant_csf_index = component_csf_index
            end do

            ! Find the angular momentum and parity of the dominant component

            block_two_j_plus_one = csf_total_j_code(dominant_csf_index)
            block_parity_sign = csf_parity_code(dominant_csf_index)


            if (csf_mixing_coefficients(dominant_csf_index+selected_position) >= 0.0_real64) cycle
            csf_mixing_coefficients(1+selected_position:csf_count+selected_position) = &
                & -csf_mixing_coefficients(1+selected_position:csf_count+selected_position)
        end do

        call timer%mark("select")
        return
    end subroutine diagonalize_hamiltonian_block
end module diagonalize_hamiltonian_block_interface
