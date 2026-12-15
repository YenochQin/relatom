! Solve for the requested eigenpairs of a Hamiltonian symmetry block.
module diagonalize_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: diagonalize_hamiltonian_block
contains

    ! Use the stored energy shift directly for a one-CSF block. Use LAPACK for small blocks.
    ! Larger blocks use Davidson with a storage mode chosen from the matrix size.
    subroutine diagonalize_hamiltonian_block(block_two_j_plus_one, block_parity_sign, max_rank_stored_element_count, &
        & dense_initial_csf_limit, per_rank_matrix_element_limit)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use rci_matrix_file_position, only: nposition
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
            matrix_partner_indices
        use orbital_csf_basis, only: csf_count
        use selected_level_indices, only: active_level_indices, active_level_count, highest_active_level_index
        use ci_restart_units, only: restart_matrix_unit
        use mpi_state, only: mpi_process_count, mpi_rank

        ! Procedure interfaces
        use multiply_sparse_hamiltonian_interface, only: multiply_sparse_hamiltonian

        ! Module dependencies
        use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix

        ! Procedure interfaces
        use multiply_restart_hamiltonian_interface, only: multiply_restart_hamiltonian

        ! Module dependencies
        use file_positioning, only: position_calculation_file

        ! Procedure interfaces
        use initialize_sparse_eigenvectors_interface, only: initialize_sparse_eigenvectors

        ! Module dependencies
        use davidson_eigensolver, only: davidson_basis_check, solve_davidson_eigenpairs
        use ci_davidson_checks, only: select_davidson_checks
        use sparse_eigensolver_initial_basis, only: estimate_sparse_initial_basis

        ! Procedure interfaces
        use initialize_dense_eigenvectors_interface, only: initialize_dense_eigenvectors

        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy, dspevx, dswap

        ! Module dependencies
        use mpi_initial_eigenvectors, only: estimate_mpi_initial_eigenvectors
        use mpi_utilities, only: allreduce_mpi_real_sum
        use mpi_utilities, only: finalize_mpi_runtime

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dlamch
        implicit none (type, external)
        integer :: storage_status

        ! Arguments
        integer, intent(out) :: block_two_j_plus_one
        integer, intent(out) :: block_parity_sign
        integer(int64), intent(in) :: max_rank_stored_element_count

        integer, intent(in) :: dense_initial_csf_limit, per_rank_matrix_element_limit

        !  Local declarations
        integer(int64) :: sparse_element_count, estimated_dense_elements_per_rank, matrix_offset, local_packed_element_count
        integer :: local_row_count, matrix_row_index, packed_element_count, file_csf_count, file_first_order_cutoff, &
            & file_mpi_rank, file_mpi_process_count, selected_position, stored_entry_count, stored_entry_index, &
            first_requested_root_index, computed_root_count, lapack_eigenvalue_count, lapack_status, source_position, &
                & matrix_storage_mode, subspace_limit, real_workspace_size, integer_workspace_size, &
            iteration_limit, expansion_block_size, eigenvalue_offset, lowest_pair_index, highest_pair_index, initial_vector_count, &
            iteration_count, matrix_vector_product_count, level_index, dominant_csf_index, unused_partner_index
        integer :: restart_record_index, davidson_status
        procedure(davidson_basis_check), pointer :: check_basis
        integer :: selected_level_index
        integer :: component_csf_index
        real(real64) :: stored_closed_shell_breit_shift,  unused_real_value, &
            stored_diagonal_value, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
                & initial_eigenvalue_placeholder, dominant_amplitude_magnitude, &
            & amplitude_magnitude, absolute_eigenvalue_tolerance

        logical :: solve_high_end, use_restart_storage, use_sparse_storage
        real(real64), pointer :: dense_eigenvalues(:), dense_eigenvectors(:), real_workspace(:), matrix_diagonal(:)
        integer, pointer :: integer_workspace(:), failed_eigenvector_indices(:), selected_pair_indices(:)

        absolute_eigenvalue_tolerance = 2*dlamch("S")
        if (mpi_rank == 0) write (output_unit, "(a)") "Diagonalizing Hamiltonian block"

        ! The restart block contains a header followed by the rows assigned to this rank.

        local_row_count = (csf_count - mpi_rank - 1 + mpi_process_count)/mpi_process_count
        if (csf_count < mpi_process_count) local_row_count = csf_count/(mpi_rank + 1)
        call position_calculation_file (0, restart_matrix_unit, nposition)

        if (csf_count == 1) then
            if (mpi_rank == 0) write (summary_output_unit, *) "Trivial eigenvalue problem."

            ! The one-CSF state has unit amplitude and zero energy relative to the block shift.

            allocate(shifted_eigenvalues(1))
            allocate(csf_mixing_coefficients(1))
            shifted_eigenvalues(1) = 0.0_real64
            csf_mixing_coefficients(1) = 1.0_real64

            ! Advance past the restart header and rows for this block.
            do restart_record_index = 1, local_row_count + 1
                read (restart_matrix_unit)
            end do

        else
            if(mpi_rank==0) write(output_unit,"(a,t25,a,i0)") "csf_count", "= ", csf_count, &
                "dense_initial_csf_limit", "= ", dense_initial_csf_limit
            if (csf_count <= dense_initial_csf_limit) then
                if (mpi_rank == 0) then
                    write (output_unit, *) &
                        "LAPACK routine DSPEVX selected for eigenvalue problem."
                    write (summary_output_unit, *) &
                        "LAPACK routine DSPEVX selected for eigenvalue problem."
                end if

                ! Allocate packed triangular storage for LAPACK.

                packed_element_count = (csf_count*(csf_count + 1))/2
                allocate(hamiltonian_values(packed_element_count))
                hamiltonian_values(:packed_element_count) = 0.0_real64


                allocate(real_workspace(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
                allocate(matrix_partner_indices(csf_count))
                read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
                if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) stop &
                    "diagonalize_hamiltonian_block:1"

                do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                    matrix_offset = int(matrix_row_index,int64)*(matrix_row_index - 1)/2
                    read (restart_matrix_unit) stored_entry_count, stored_closed_shell_breit_shift, &
                        & (real_workspace(stored_entry_index),stored_entry_index=1,stored_entry_count), &
                        & (matrix_partner_indices(stored_entry_index),stored_entry_index=1,&
                        stored_entry_count)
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

                ! Combine the packed matrix across ranks for LAPACK.

                call allreduce_mpi_real_sum (hamiltonian_values, packed_element_count)

                ! Solve for the interval from the lowest to the highest requested eigenpair.

                first_requested_root_index = csf_count
                do selected_level_index = 1, active_level_count
                    first_requested_root_index = min(first_requested_root_index,active_level_indices(selected_level_index))
                end do
                computed_root_count = highest_active_level_index - first_requested_root_index + 1
                allocate(dense_eigenvalues(computed_root_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate dense_eigenvalues"
                allocate(dense_eigenvectors(csf_count*computed_root_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate dense_eigenvectors"
                allocate(real_workspace(csf_count*8), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
                allocate(integer_workspace(csf_count*5), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate integer_workspace"
                allocate(failed_eigenvector_indices(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate failed_eigenvector_indices"
                call dspevx ("V", "I", "U", csf_count, hamiltonian_values, unused_real_value, unused_real_value, &
                    & first_requested_root_index, highest_active_level_index&
                    , absolute_eigenvalue_tolerance, lapack_eigenvalue_count, dense_eigenvalues, dense_eigenvectors, &
                        & csf_count, real_workspace, integer_workspace, failed_eigenvector_indices, lapack_status)
                if (lapack_status /= 0) &
                    call finalize_mpi_runtime("maneig: Failure in DSPEVX [LAPACK]",mpi_rank)
                if (associated(real_workspace)) then
                    deallocate(real_workspace)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: real_workspace is not allocated"
                end if
                if (associated(integer_workspace)) then
                    deallocate(integer_workspace)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: integer_workspace is not allocated"
                end if
                if (associated(failed_eigenvector_indices)) then
                    deallocate(failed_eigenvector_indices)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: failed_eigenvector_indices is not allocated"
                end if
                deallocate(hamiltonian_values)

                ! Keep only the requested eigenpairs.

                allocate(shifted_eigenvalues(active_level_count))
                allocate(csf_mixing_coefficients(int(csf_count,int64)*active_level_count))

                do selected_level_index = 1, active_level_count
                    source_position = active_level_indices(selected_level_index)
                    shifted_eigenvalues(selected_level_index) = dense_eigenvalues(source_position - first_requested_root_index + 1)
                    selected_position = csf_count*(selected_level_index - 1)
                    source_position = csf_count*(source_position - first_requested_root_index)
                    call dcopy (csf_count, dense_eigenvectors(source_position + 1:source_position+(csf_count)), 1, &
                        & csf_mixing_coefficients(selected_position+1:selected_position+(csf_count)), 1)
                end do
                if (associated(dense_eigenvalues)) then
                    deallocate(dense_eigenvalues)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: dense_eigenvalues is not allocated"
                end if
                if (associated(dense_eigenvectors)) then
                    deallocate(dense_eigenvectors)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: dense_eigenvectors is not allocated"
                end if

            else

                if (mpi_rank == 0) write (summary_output_unit,*)"solve_davidson_eigenpairs routine selected" &
                    //" for eigenvalue problem;"
                if (mpi_rank == 0) write (output_unit, "(a,t35,a,i0)") &
                    "stored_matrix_element_count", "= ", stored_matrix_element_count

                ! Use the largest sparse element count across ranks and estimate the packed dense count per rank.

                sparse_element_count = max_rank_stored_element_count
                estimated_dense_elements_per_rank = (int(csf_count,int64)+mpi_process_count-1)/mpi_process_count
                estimated_dense_elements_per_rank = estimated_dense_elements_per_rank*((int(csf_count,int64)+1)/2)
                if (mpi_rank == 0) write(output_unit,"(a,t35,a,i0)") "sparse_element_count", "= ", sparse_element_count, &
                    "estimated_dense_elements_per_rank", "= ", estimated_dense_elements_per_rank, &
                    "per_rank_matrix_element_limit", "= ", per_rank_matrix_element_limit
                use_restart_storage = .false.
                if ( sparse_element_count > per_rank_matrix_element_limit) then
                    use_restart_storage =.true.
                    use_sparse_storage=.true.
                else

                    if (sparse_element_count < estimated_dense_elements_per_rank ) then
                        use_sparse_storage = .true.
                    else
                        use_sparse_storage = .false.
                    end if
                end if

                allocate(matrix_diagonal(csf_count), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate matrix_diagonal"
                matrix_diagonal = 0.0_real64
                if (use_restart_storage) then
                    if (mpi_rank == 0)  then
                        write (output_unit, *) " matrix stored on disc;"
                        write (summary_output_unit, *) " matrix stored on disc;"
                    end if

                    ! In disk mode retain the diagonal and stream sparse rows from the restart file.

                    matrix_storage_mode = 1

                    if (mpi_rank == 0) write (output_unit, "(a)") "Reading the restart matrix diagonal"
                    read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
                    if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) &
                        & stop &
                        "diagonalize_hamiltonian_block:2"

                    do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                        read (restart_matrix_unit) stored_entry_count, stored_closed_shell_breit_shift, (unused_real_value, &
                            & stored_entry_index=2,stored_entry_count), stored_diagonal_value, &
                            (unused_partner_index, stored_entry_index=1,stored_entry_count)
                        matrix_diagonal(matrix_row_index) = stored_diagonal_value - hamiltonian_energy_shift
                    end do
                else
                    use_restart_storage = .false.
                    if (use_sparse_storage) then

                        ! Read the restart rows into sparse storage.
                        if (mpi_rank == 0) then
                            write (summary_output_unit, *) " sparse matrix stored in memory"
                            write ( output_unit, *) " sparse matrix stored in memory"
                        end if

                        matrix_storage_mode = 2
                        if (mpi_rank /= 0) write (output_unit, "(a,i0,a,i0)") &
                            "Rank ", mpi_rank, " stored_matrix_element_count = ", stored_matrix_element_count
                        allocate(hamiltonian_values(stored_matrix_element_count))
                        allocate(matrix_partner_indices(stored_matrix_element_count))
                        allocate(stored_segment_end_offsets(0:csf_count))
                        matrix_offset = 0_int64
                        stored_segment_end_offsets = 0_int64

                        read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
                        if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) &
                            stop "diagonalize_hamiltonian_block:3"
                        do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                            read (restart_matrix_unit) stored_entry_count, stored_closed_shell_breit_shift, &
                                & (hamiltonian_values(stored_entry_index+matrix_offset),stored_entry_index=1,stored_entry_count), (&
                                matrix_partner_indices(stored_entry_index + matrix_offset),stored_entry_index=1,stored_entry_count)
                            matrix_offset = matrix_offset + stored_entry_count
                            hamiltonian_values(matrix_offset) = hamiltonian_values(matrix_offset) - hamiltonian_energy_shift
                            matrix_diagonal(matrix_row_index) = hamiltonian_values(matrix_offset)
                            stored_segment_end_offsets(matrix_row_index) = matrix_offset
                        end do
                    else
                        ! Read the restart rows into packed dense storage.
                        if (mpi_rank == 0) then
                            write (summary_output_unit,*) " full matrix stored in memory"
                            write ( output_unit,*) " full matrix stored in memory"
                        end if

                        matrix_storage_mode = 3

                        ! Count the packed lower-triangular entries assigned to this rank.

                        local_packed_element_count = 0
                        do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                            local_packed_element_count = local_packed_element_count + matrix_row_index
                        end do

                        allocate(hamiltonian_values(local_packed_element_count))
                        hamiltonian_values = 0.0_real64
                        allocate(real_workspace(csf_count), stat=storage_status)
                        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
                        allocate(matrix_partner_indices(csf_count))

                        read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
                        if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) &
                            stop "diagonalize_hamiltonian_block:4"

                        matrix_offset = 0_int64
                        do matrix_row_index = mpi_rank + 1, csf_count, mpi_process_count
                            read (restart_matrix_unit) stored_entry_count, stored_closed_shell_breit_shift, &
                                & (real_workspace(stored_entry_index),stored_entry_index=1,stored_entry_count), &
                                & (matrix_partner_indices(stored_entry_index),&
                                stored_entry_index=1,stored_entry_count)
                            real_workspace(stored_entry_count) = real_workspace(stored_entry_count) - hamiltonian_energy_shift
                            matrix_diagonal(matrix_row_index) = real_workspace(stored_entry_count)
                            do stored_entry_index = 1, stored_entry_count
                                hamiltonian_values(matrix_offset+matrix_partner_indices(stored_entry_index)) = &
                                    & real_workspace(stored_entry_index)
                            end do
                            matrix_offset = matrix_offset + matrix_row_index
                        end do
                        if (associated(real_workspace)) then
                            deallocate(real_workspace)
                        else
                            write(error_unit,'(a)') "diagonalize_hamiltonian_block: real_workspace is not allocated"
                        end if
                        deallocate(matrix_partner_indices)

                    end if
                end if

                ! Collect the complete diagonal on every rank.

                call allreduce_mpi_real_sum (matrix_diagonal, csf_count)
                ! Choose the maximum Davidson subspace dimension.
                subspace_limit = min(csf_count,2*highest_active_level_index + 60)
                real_workspace_size = 2*csf_count*subspace_limit + subspace_limit*subspace_limit*2 + 11*subspace_limit + &
                    highest_active_level_index
                allocate(real_workspace(real_workspace_size), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
                real_workspace(1:real_workspace_size) = 0.0_real64
                integer_workspace_size = 6*subspace_limit + highest_active_level_index
                allocate(integer_workspace(integer_workspace_size), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate integer_workspace"
                eigenvalue_tolerance = 1.0e-17_real64

                coefficient_tolerance = 1.0e-9_real64
                residual_tolerance = 1.0e-9_real64

                iteration_limit = max(highest_active_level_index*100,csf_count/10)
                allocate(selected_pair_indices(subspace_limit), stat=storage_status)
                if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate selected_pair_indices"

                allocate(shifted_eigenvalues(highest_active_level_index))
                allocate(csf_mixing_coefficients(int(csf_count,int64)*highest_active_level_index))

                initial_eigenvalue_placeholder = 10.0e99_real64
                shifted_eigenvalues = initial_eigenvalue_placeholder

                ! Compute the eigenpairs in each block

                computed_root_count = highest_active_level_index
                if (use_restart_storage) then
                    expansion_block_size = computed_root_count
                else
                    expansion_block_size = 1
                end if
                eigenvalue_offset = csf_count*computed_root_count

                lowest_pair_index = 1
                highest_pair_index = computed_root_count
                initial_vector_count = computed_root_count
                ! Call Davidson eigensolver
                call select_davidson_checks(check_basis)
                select case (matrix_storage_mode)
                case (1)
                    ! Use the restart file for sparse matrix-vector products.
                    if (mpi_rank == 0) write (output_unit, *)  " Initializing eigenvectors from the sparse matrix on disk"
                    call position_calculation_file (0, restart_matrix_unit, nposition)
                    call initialize_sparse_eigenvectors (dense_initial_csf_limit, csf_count, mpi_rank, mpi_process_count, &
                        & initial_vector_count, &
                        & real_workspace, &
                        & restart_matrix_unit, &
                        hamiltonian_energy_shift)
                    if (mpi_rank == 0) write (output_unit, "(a)") "Initialized eigenvectors from the restart matrix."
                    if (csf_count> dense_initial_csf_limit) then
                        if (mpi_rank == 0) write (output_unit, "(a)") "Solving Davidson eigenpairs"
                        call solve_davidson_eigenpairs (multiply_restart_hamiltonian,csf_count,subspace_limit,matrix_diagonal, &
                            & lowest_pair_index, &
                            & highest_pair_index,            &
                            selected_pair_indices,initial_vector_count,expansion_block_size,eigenvalue_tolerance, &
                            & coefficient_tolerance, &
                            & residual_tolerance,iteration_limit,   &
                            real_workspace,real_workspace_size,integer_workspace,integer_workspace_size,solve_high_end, &
                            & iteration_count, &
                            matrix_vector_product_count, davidson_status, report_residuals=(mpi_rank == 0), check_basis=check_basis)
                    end if

                case (2)
                    ! Use in-memory sparse matrix-vector products.
                    if (mpi_rank == 0) write (output_unit, *)  " Initializing eigenvectors from the sparse matrix in memory"
                    call estimate_mpi_initial_eigenvectors (dense_initial_csf_limit, &
                        & csf_count,initial_vector_count,real_workspace, &
                        & hamiltonian_values, &
                        & stored_segment_end_offsets,matrix_partner_indices)
                    if(csf_count> dense_initial_csf_limit) then
                        call solve_davidson_eigenpairs (multiply_mpi_sparse_matrix,csf_count,subspace_limit,matrix_diagonal, &
                            & lowest_pair_index,highest_pair_index,        &
                            selected_pair_indices,initial_vector_count,expansion_block_size,eigenvalue_tolerance, &
                            & coefficient_tolerance, &
                            & residual_tolerance,iteration_limit,   &
                            real_workspace,real_workspace_size,integer_workspace,integer_workspace_size,solve_high_end, &
                            & iteration_count, &
                            matrix_vector_product_count, davidson_status, report_residuals=(mpi_rank == 0), check_basis=check_basis)
                    end if

                    deallocate(hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets)

                case (3)
                    ! Use in-memory dense matrix-vector products.
                    if (mpi_rank == 0) write (output_unit, *)  " Initializing eigenvectors from the dense matrix in memory"
                    call initialize_dense_eigenvectors &
                        & (dense_initial_csf_limit,csf_count,initial_vector_count,real_workspace,hamiltonian_values)
                    if (csf_count> dense_initial_csf_limit) then
                        call solve_davidson_eigenpairs (multiply_sparse_hamiltonian,csf_count,subspace_limit,matrix_diagonal, &
                            & lowest_pair_index, &
                            & highest_pair_index,            &
                            selected_pair_indices,initial_vector_count,expansion_block_size,eigenvalue_tolerance, &
                            & coefficient_tolerance, &
                            & residual_tolerance,iteration_limit, &
                            real_workspace,real_workspace_size,integer_workspace,integer_workspace_size,solve_high_end, &
                            & iteration_count, &
                            matrix_vector_product_count, davidson_status, report_residuals=(mpi_rank == 0), check_basis=check_basis)
                    end if
                    deallocate(hamiltonian_values)
                end select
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
                if (mpi_rank == 0) then
                    write (summary_output_unit, *) " ", iteration_count, " iterations;"
                    write (summary_output_unit, *) " ", matrix_vector_product_count, " matrix-vector multiplies."
                end if
                if (davidson_status /= 0) then
                    if (mpi_rank == 0) write(error_unit, '(a,i0)') "Davidson failed, davidson_status = ", davidson_status
                    stop 1, quiet=.true.
                end if

                ! Put the eigenpairs in order, overwriting as necessary

                call dcopy (computed_root_count, real_workspace(eigenvalue_offset+1:eigenvalue_offset+(computed_root_count)), &
                    & 1, shifted_eigenvalues, 1)
                call dcopy (csf_count*computed_root_count, real_workspace(1:csf_count*computed_root_count), 1, &
                    & csf_mixing_coefficients, 1)
                if (associated(real_workspace)) then
                    deallocate(real_workspace)
                else
                    write(error_unit,'(a)') "diagonalize_hamiltonian_block: real_workspace is not allocated"
                end if

                ! Rearrange and reallocate storage for the eigenpairs
                ! as necessary

                if (active_level_count < highest_active_level_index) then
                    allocate(integer_workspace(highest_active_level_index), stat=storage_status)
                    if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate integer_workspace"
                    do selected_level_index = 1, highest_active_level_index
                        integer_workspace(selected_level_index) = selected_level_index
                    end do
                    do selected_level_index = 1, active_level_count
                        selected_position = active_level_indices(selected_level_index)
                        source_position = integer_workspace(selected_level_index)
                        if (selected_position == source_position) cycle
                        call dswap (1, shifted_eigenvalues(selected_position:(selected_position)+((1)-1)), 1, &
                            & shifted_eigenvalues(selected_level_index:(selected_level_index)+((1)-1)), 1)
                        integer_workspace(selected_level_index) = integer_workspace(selected_position)
                        integer_workspace(selected_position) = source_position
                        selected_position = csf_count*(selected_position - 1)
                        source_position = csf_count*(selected_level_index - 1)
                        call dswap (csf_count, csf_mixing_coefficients(selected_position+1:selected_position+(csf_count)), 1, &
                            & csf_mixing_coefficients(source_position+1:source_position+(csf_count)), 1)
                    end do
                    if (associated(integer_workspace)) then
                        deallocate(integer_workspace)
                    else
                        write(error_unit,'(a)') "diagonalize_hamiltonian_block: integer_workspace is not allocated"
                    end if
                    shifted_eigenvalues = shifted_eigenvalues(:active_level_count)
                    csf_mixing_coefficients = csf_mixing_coefficients(:int(csf_count,int64)*active_level_count)

                end if

            end if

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

        return
    end subroutine diagonalize_hamiltonian_block
end module diagonalize_hamiltonian_block_interface
