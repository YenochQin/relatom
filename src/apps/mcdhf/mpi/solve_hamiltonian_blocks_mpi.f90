! Distribute Hamiltonian assembly and solve the requested symmetry blocks.
module solve_hamiltonian_blocks_mpi_interface
    use scf_iteration_output, only: write_average_energy
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_hamiltonian_blocks_mpi
contains

    ! Use the dominant CSF to assign ASF symmetry and fix the sign of each eigenvector.
    subroutine solve_hamiltonian_blocks_mpi(first_davidson_solve, options, iteration, assess)
        use scf_policy, only: detailed_scf
        use scf_diagnostics, only: report_block_residuals,local_hamiltonian_square
        use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
        use solver_memory, only: solver_requirements
        use mpi_solver_memory, only: check_mpi_solver
        use memory_ledger, only: memory_object
        use angular_reader, only: row_loan
        use mcdhf_solver_memory, only: mcdhf_block_plan,matrix_boundary,release_block_matrix
        use mcdhf_initial_basis, only: valid_previous_basis
        use solver_dimensions, only: davidson_options
        use scf_iteration_state, only: first_hamiltonian_solve
        ! Module dependencies
        use angular_solver_input, only: angular_input
        use rmcdhf_mcp_io, only: read_batch_records, select_sparse, profile_indexed_matrix_skip, mcp_now, profile_stage
        use angular_verification, only: log_matrix
        use mcp_density_contractions, only: record_solver_workspace
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use scf_damping_factors, only: mixing_damping_factors
        use ci_root_phase, only: damp_ci_roots
        use atomic_calculation_state, only: requested_level_indices
        use mixing_file_format, only: write_mixing_block
        use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
        use mpi_davidson_checks, only: broadcast_values, check_mpi, diagnostics_enabled
        use debug_output_settings, only: general_debug_flags
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, symmetry_block_count, &
            highest_selected_level_by_block
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
            matrix_partner_indices
        use mpi_state, only: mpi_bcast, mpi_logical, mpi_allreduce, mpi_barrier, mpi_comm_world, &
            mpi_double_precision, mpi_error_code, &
            mpi_process_count, mpi_rank, mpi_sum
        use orbital_csf_basis, only: csf_count
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block

        ! Procedure interfaces
        use assemble_hamiltonian_block_interface, only: assemble_hamiltonian_block
        use diagonalize_hamiltonian_block_mpi_interface, only: diagonalize_hamiltonian_block_mpi
        use blas_lapack_interfaces, only: dcopy
        implicit none (type, external)

        ! Arguments
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: iteration
        logical, optional, intent(in) :: assess
        logical :: checking
        real(real64) :: matrix_square
        logical, intent(in) ::  first_davidson_solve

        ! Local declarations
        type(solver_requirements) :: plan
        logical :: warm,checks
        integer :: roots,levels
        integer :: storage_status
        type(memory_object) :: indices,values,previous_mix,ends
        type(row_loan) :: rows
        integer(int64) :: index_bytes
        integer(int64) :: diagonal_element_index,previous_bytes
        integer :: symmetry_block_index, mixing_component_index, &
            block_csf_offset, block_eigenvalue_offset, block_mixing_offset, csf_index
        integer, allocatable :: mcp_column_ends(:)
        real(real64), pointer :: mixing_vector_workspace(:)
        real(real64) :: global_diagonal_sum, hamiltonian_stage_start_time

        previous_bytes = 0
        checking = .false.
        if (present(assess)) checking = assess
        if (checking.and..not.first_hamiltonian_solve) error stop "Assessment requires fresh Hamiltonian workspace"

        checks = diagnostics_enabled()
        if (.not. first_hamiltonian_solve) then
            plan = solver_requirements(stage='previous_mixing')
            if (mpi_rank == 0) plan%assembly = 8_int64*mixing_coefficient_storage_size
            call check_mpi_solver(plan,0)
        end if
        ! Keep one workspace for the previous eigenvector estimates.
        ! Save previous estimate of eigenvectors

        if (mpi_rank == 0 .and. .not.first_hamiltonian_solve) then
            call previous_mix%request('mixing_copy',mpi_rank,0,8_int64*mixing_coefficient_storage_size)
            allocate(mixing_vector_workspace(mixing_coefficient_storage_size), stat=storage_status)
            call previous_mix%acquire(storage_status,promised=8_int64*mixing_coefficient_storage_size)
            if (storage_status /= 0) call fail_input_io_mpi(storage_status,-1,"MCDHF mixing workspace")
            previous_bytes = 8*size(mixing_vector_workspace,kind=int64)
            call dcopy (mixing_coefficient_storage_size, csf_mixing_coefficients, 1, mixing_vector_workspace, 1)
            call previous_mix%touch()
        end if

        ! Rewind the MCP channels before starting the block solve.

        ! Do the job block by block

        do symmetry_block_index = 1, symmetry_block_count

            hamiltonian_stage_start_time = mcp_now()
            csf_count = csf_counts_by_block(symmetry_block_index)
            if (eigenvector_counts_by_block(symmetry_block_index) == 0) then
                call profile_indexed_matrix_skip(symmetry_block_index)
                call profile_stage("matrix_skipped",0,symmetry_block_index,hamiltonian_stage_start_time)
                cycle
            end if

            block_csf_offset = csf_offsets_by_block(symmetry_block_index)
            block_eigenvalue_offset = eigenvalue_offsets_by_block(symmetry_block_index)
            block_mixing_offset = mixing_offsets_by_block(symmetry_block_index)
            roots = highest_selected_level_by_block(symmetry_block_index)
            levels = eigenvector_counts_by_block(symmetry_block_index)
            warm = .false.
            if (mpi_rank == 0 .and. .not. first_davidson_solve .and. csf_count > options%direct_diagonalization_limit) &
                warm = valid_previous_basis(requested_level_indices(block_eigenvalue_offset+1:block_eigenvalue_offset+levels), &
                    roots,csf_count,block_mixing_offset)
            call mpi_bcast(warm,1,mpi_logical,0,mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF preflight basis selection")
            call matrix_boundary("matrix_before",symmetry_block_index,iteration,previous=previous_bytes)
            plan = mcdhf_block_plan(symmetry_block_index,roots,levels,options, &
                read_batch_records,.true.,mpi_rank == 0,warm,checks, &
                general_debug_flags(3),detailed_scf,assess=checking)
            call check_mpi_solver(plan,symmetry_block_index)
            call record_solver_workspace(plan%peak())
            call select_sparse(symmetry_block_index,"matrix")
            stored_matrix_element_count = angular_input%current%sparse_positions
            index_bytes = 8_int64*(csf_count+1_int64)
            call indices%request('matrix_indices',mpi_rank,symmetry_block_index,index_bytes)
            call ends%request('matrix_columns',mpi_rank,symmetry_block_index, &
                4*(angular_input%file%blocks(symmetry_block_index)%local_columns+1))
            allocate(stored_segment_end_offsets(0:csf_count), &
                mcp_column_ends(0:angular_input%file%blocks(symmetry_block_index)%local_columns),stat=storage_status)
            call indices%acquire(storage_status,promised=index_bytes)
            call ends%acquire(storage_status)
            if (storage_status /= 0) call fail_input_io_mpi(storage_status,-1,"MCDHF sparse offsets")
            stored_segment_end_offsets = 0_int64
            mcp_column_ends(0) = 0
            call angular_input%borrow_row_indices(symmetry_block_index,matrix_partner_indices,rows)
            call matrix_boundary("matrix_indices",symmetry_block_index,iteration,mcp_column_ends,previous_bytes)
            mcp_column_ends(1:) = angular_input%current%column_ends(2:)
            stored_segment_end_offsets(mpi_rank+1:csf_count:mpi_process_count) = int(mcp_column_ends(1:), int64)

            call indices%touch()
            call ends%touch()
            call values%request('matrix_values',mpi_rank,symmetry_block_index,8_int64*stored_matrix_element_count)
            allocate(hamiltonian_values(stored_matrix_element_count),stat=storage_status)
            call values%acquire(storage_status,promised=8_int64*stored_matrix_element_count)
            if (storage_status /= 0) call fail_input_io_mpi(storage_status,-1,"MCDHF Hamiltonian allocation")
            hamiltonian_values = 0.0_real64
            call values%touch()
            call assemble_hamiltonian_block (symmetry_block_index, mpi_rank, mpi_process_count, mcp_column_ends)
            call matrix_boundary("matrix_assembled",symmetry_block_index,iteration,mcp_column_ends,previous_bytes)
            deallocate(mcp_column_ends)
            call ends%release()
            call matrix_boundary("columns_released",symmetry_block_index,iteration,previous=previous_bytes)
            call log_matrix("H",symmetry_block_index,hamiltonian_values)
            call profile_stage("matrix_assembly",0,symmetry_block_index,hamiltonian_stage_start_time)
            ! Determine average energy
            hamiltonian_energy_shift = 0.0_real64
            do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                hamiltonian_energy_shift = hamiltonian_energy_shift + hamiltonian_values(stored_segment_end_offsets(csf_index))
            end do
            hamiltonian_stage_start_time = mcp_now()
            call mpi_barrier(mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF assembly barrier")
            call profile_stage("matrix_barrier",0,symmetry_block_index,hamiltonian_stage_start_time)
            hamiltonian_stage_start_time = mcp_now()
            call mpi_allreduce (hamiltonian_energy_shift,global_diagonal_sum,1,mpi_double_precision,mpi_sum,  &
                mpi_comm_world,mpi_error_code)
            call check_mpi(mpi_error_code,"MCDHF average energy")
            call profile_stage("matrix_reduction",0,symmetry_block_index,hamiltonian_stage_start_time)
            hamiltonian_energy_shift = global_diagonal_sum / csf_count
            if (checking) then
                ! Use the saved shift so the stored shifted eigenvalues retain their meaning.
                matrix_square = local_hamiltonian_square(csf_count,mpi_rank,mpi_process_count)
                call mpi_allreduce(matrix_square,global_diagonal_sum,1,mpi_double_precision,mpi_sum,mpi_comm_world,mpi_error_code)
                call check_mpi(mpi_error_code,"Saved Hamiltonian Frobenius norm")
                matrix_square = global_diagonal_sum
                hamiltonian_energy_shift = mean_energy_by_block(symmetry_block_index)
            else
                mean_energy_by_block(symmetry_block_index) = hamiltonian_energy_shift
            end if

            !  Print Hamiltonian matrix and average energy

            if (mpi_rank == 0) call write_average_energy(hamiltonian_energy_shift,symmetry_block_index)

            ! Subtract the average energy from the diagonal elements
            ! to reduce the condition number of the matrix
            do mixing_component_index = mpi_rank + 1, csf_count, mpi_process_count
                diagonal_element_index = stored_segment_end_offsets(mixing_component_index)
                hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) - hamiltonian_energy_shift
            end do

            call log_matrix("H_shifted",symmetry_block_index,hamiltonian_values)

            if (checking) then
                call report_block_residuals(multiply_mpi_sparse_matrix,iteration,symmetry_block_index,csf_count, &
                    block_mixing_offset,block_eigenvalue_offset,levels,mpi_rank==0,sqrt(matrix_square))
                call release_block_matrix(symmetry_block_index,iteration,previous_bytes,rows,values,indices)
                cycle
            end if
            ! Compute and store eigenpairs
            call diagonalize_hamiltonian_block_mpi (first_davidson_solve, general_debug_flags(3),                      &
                symmetry_block_index, block_csf_offset, block_eigenvalue_offset, block_mixing_offset, total_csf_count,options,warm)

            if (mpi_rank == 0 .and. .not.first_hamiltonian_solve) then
                call damp_ci_roots(csf_count, symmetry_block_index, &
                    requested_level_indices(block_eigenvalue_offset+1: &
                        block_eigenvalue_offset+eigenvector_counts_by_block(symmetry_block_index)), &
                    mixing_damping_factors(block_eigenvalue_offset+1:), mixing_vector_workspace(block_mixing_offset+1:), &
                    csf_mixing_coefficients(block_mixing_offset+1:), abort_input_mpi)
            end if

            ! Publish exactly the arrays that enter the density contractions, including
            ! trivial and direct blocks and the first (undamped) SCF solution.
            call broadcast_values(shifted_eigenvalues(block_eigenvalue_offset+1), &
                int(eigenvector_counts_by_block(symmetry_block_index),int64))
            call broadcast_values(csf_mixing_coefficients(block_mixing_offset+1), &
                int(csf_count,int64)*eigenvector_counts_by_block(symmetry_block_index))
            if (mpi_rank == 0) then
                block
                    integer :: selected_root_indices
                    integer(int64) :: block_mixing_vectors
                    selected_root_indices = eigenvector_counts_by_block(symmetry_block_index)
                    block_mixing_vectors = int(csf_count,int64)*selected_root_indices
                    call write_mixing_block(mixing_output_unit, symmetry_block_index, &
                        requested_level_indices(block_eigenvalue_offset+1:block_eigenvalue_offset+selected_root_indices), &
                        hamiltonian_energy_shift + shifted_eigenvalues(block_eigenvalue_offset+ &
                            & 1:block_eigenvalue_offset+selected_root_indices), &
                        csf_mixing_coefficients(block_mixing_offset+1:block_mixing_offset+block_mixing_vectors), abort_input_mpi)
                end block
            end if

            if (detailed_scf) call report_block_residuals(multiply_mpi_sparse_matrix,iteration, &
                symmetry_block_index,csf_count,block_mixing_offset,block_eigenvalue_offset, &
                eigenvector_counts_by_block(symmetry_block_index),mpi_rank==0)
            call release_block_matrix(symmetry_block_index,iteration,previous_bytes,rows,values,indices)

        end do
        if (checking) return
        if (mpi_rank == 0 .and. .not.first_hamiltonian_solve) deallocate(mixing_vector_workspace)
        call previous_mix%release()
        first_hamiltonian_solve = .false.
    end subroutine solve_hamiltonian_blocks_mpi
end module solve_hamiltonian_blocks_mpi_interface
