! Solve a serial CI block using the ordered restart stream.
module ci_block_solution
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use ci_storage_plan, only: ci_choice,choose_ci_storage
    use solver_memory, only: ci_direct, ci_disk, local_packed_count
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
    use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix
    use multiply_restart_hamiltonian_interface, only: multiply_restart_hamiltonian
    use initialize_sparse_eigenvectors_interface, only: initialize_sparse_eigenvectors
    use davidson_eigensolver, only: davidson_matrix_vector_operator, solve_davidson_eigenpairs
    use sparse_eigensolver_initial_basis, only: estimate_sparse_initial_basis, solve_serial_packed
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use blas_lapack_interfaces, only: dlamch
    implicit none (type, external)
    private
    public :: plan_block, load_direct, solve_direct, load_iterative, initial_basis, solve_iterative, select_levels

    type, public :: ci_block
        type(ci_choice) :: choice
        integer :: initial,first,roots,limit,length,integer_size,budget,width,vectors
        logical :: disk
        procedure(davidson_matrix_vector_operator), pointer, nopass :: multiply
        real(real64), allocatable :: work(:),diagonal(:)
        integer, allocatable :: scratch(:),selected(:)
    end type
contains
    subroutine plan_block(b,options,in_memory_storage_word_limit)
        type(ci_block), intent(out) :: b
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: in_memory_storage_word_limit

        ! Reject impossible column offsets before revisiting records or allocating matrix storage.
        b%initial = options%initial_order(csf_count)
        if (highest_active_level_index < 1 .or. highest_active_level_index > b%initial) &
            error stop "Invalid CI initial root interval"
        b%first = 1
        b%choice = choose_ci_storage(csf_count,options%direct_diagonalization_limit,stored_matrix_element_count, &
            in_memory_storage_word_limit,.false.,1)
        if (b%choice%storage < 0) error stop "CI sparse size overflow"
        if (b%choice%storage == ci_direct) b%first = minval(active_level_indices(:active_level_count))
        b%roots = highest_active_level_index-b%first+1
        b%limit = options%subspace_limit(csf_count,b%roots)
        b%length = davidson_workspace_size(csf_count,b%roots,b%limit)
        if (b%length == 0) error stop "CI Davidson workspace offsets overflow"
    end subroutine plan_block

    subroutine load_direct(b)
        type(ci_block), intent(inout) :: b
        integer :: storage_status, matrix_row_index, stored_entry_count
        integer(int64) :: matrix_offset
        integer :: packed_element_count, stored_entry_index

        packed_element_count = int(local_packed_count(csf_count,0,1))
        write (output_unit, *) &
            "LAPACK routine DSPEVX selected for eigenvalue problem."
        write (summary_output_unit, *) &
            "LAPACK routine DSPEVX selected for eigenvalue problem."

        ! Allocate packed triangular storage for LAPACK.

        allocate(hamiltonian_values(packed_element_count))
        hamiltonian_values(:packed_element_count) = 0.0_real64

        allocate(b%work(csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
        allocate(matrix_partner_indices(csf_count))
        call read_matrix_header(restart_matrix_unit, csf_count, 0, 1)

        do matrix_row_index = 0 + 1, csf_count, 1
            matrix_offset = int(matrix_row_index,int64)*(matrix_row_index - 1)/2
            call read_matrix_row(restart_matrix_unit, matrix_row_index, stored_entry_count, &
                b%work, matrix_partner_indices)
            ! Each stored row ends with its diagonal entry.
            do stored_entry_index = 1, stored_entry_count - 1
                hamiltonian_values(matrix_offset+matrix_partner_indices(stored_entry_index)) = &
                    & b%work(stored_entry_index)
            end do
            hamiltonian_values(matrix_offset+matrix_partner_indices(stored_entry_count)) = &
                b%work(stored_entry_count) - hamiltonian_energy_shift

        end do

        deallocate(b%work)
        deallocate(matrix_partner_indices)

        ! Solve for the interval from the lowest to the highest requested eigenpair.

        allocate(b%work(b%length),stat=storage_status)
        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate direct results"
    end subroutine load_direct

    subroutine solve_direct(b)
        type(ci_block), intent(inout) :: b

        call solve_serial_packed(hamiltonian_values,csf_count,csf_count,b%first, &
            b%roots,2*dlamch("S"),b%work)
        deallocate(hamiltonian_values)
    end subroutine solve_direct

    subroutine load_iterative(b,options)
        type(ci_block), intent(inout) :: b
        type(davidson_options), intent(in) :: options
        integer :: storage_status, matrix_row_index, stored_entry_count
        integer(int64) :: matrix_offset

        write (summary_output_unit,*)"solve_davidson_eigenpairs routine selected for eigenvalue problem;"

        allocate(b%diagonal(csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate matrix_diagonal"
        b%disk = b%choice%storage == ci_disk
        if (b%disk) then
            write (summary_output_unit, *) " matrix stored on disc;"
            b%multiply => multiply_restart_hamiltonian
        else
            b%multiply => multiply_sparse_symmetric_matrix
            ! Read the restart rows into sparse storage.
            write (summary_output_unit, *) &
                " matrix stored in sparse representation in core;"

            allocate(hamiltonian_values(stored_matrix_element_count))
            allocate(matrix_partner_indices(stored_matrix_element_count))
            allocate(stored_segment_end_offsets(0:csf_count))
            matrix_offset = 0_int64
            stored_segment_end_offsets = 0_int64

            call read_matrix_header(restart_matrix_unit, csf_count, 0, 1)
            do matrix_row_index = 0 + 1, csf_count, 1
                call read_matrix_row(restart_matrix_unit, matrix_row_index, stored_entry_count, &
                    hamiltonian_values(matrix_offset+1:), matrix_partner_indices(matrix_offset+1:))
                matrix_offset = matrix_offset + stored_entry_count
                hamiltonian_values(matrix_offset) = hamiltonian_values(matrix_offset) - hamiltonian_energy_shift
                b%diagonal(matrix_row_index) = hamiltonian_values(matrix_offset)
                stored_segment_end_offsets(matrix_row_index) = matrix_offset
            end do
            if (matrix_offset /= stored_matrix_element_count) error stop "Incomplete CI sparse storage"
        end if
        allocate(b%work(b%length), stat=storage_status)
        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate real_workspace"
        b%integer_size = 6*b%limit + highest_active_level_index
        allocate(b%scratch(b%integer_size), stat=storage_status)
        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate integer_workspace"

        b%budget = options%ci_iteration_limit(csf_count,highest_active_level_index)
        allocate(b%selected(b%limit), stat=storage_status)
        if (storage_status /= 0) error stop "diagonalize_hamiltonian_block: cannot allocate selected_pair_indices"

        ! Compute the eigenpairs in each block

        b%width = options%expansion_width(b%roots,b%disk)
        call options%report_block(csf_count,b%roots,b%limit,b%width,b%budget)

        b%vectors = b%roots
    end subroutine load_iterative

    subroutine initial_basis(b)
        type(ci_block), intent(inout) :: b

        if (b%disk) then
            write (output_unit, *) " Initializing eigenvectors from the sparse matrix on disk"
            call initialize_sparse_eigenvectors(b%initial,csf_count,0,1, &
                b%vectors,b%work,restart_matrix_unit,hamiltonian_energy_shift,b%diagonal)
        else
            write (output_unit, *) " Initializing eigenvectors from the sparse matrix in memory"
            call estimate_sparse_initial_basis(b%initial,csf_count,b%vectors, &
                b%work,hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices)
        end if
    end subroutine initial_basis

    subroutine solve_iterative(b,options)
        type(ci_block), intent(inout) :: b
        type(davidson_options), intent(in) :: options
        integer :: lowest_pair_index, highest_pair_index, iteration_count, matrix_vector_product_count, davidson_status
        real(real64) :: eigenvalue_tolerance, coefficient_tolerance, residual_tolerance
        logical :: solve_high_end

        lowest_pair_index = 1
        highest_pair_index = b%roots
        eigenvalue_tolerance = options%eigenvalue_tolerance
        coefficient_tolerance = options%coefficient_tolerance
        residual_tolerance = options%residual_tolerance
        call solve_davidson_eigenpairs(b%multiply,csf_count,b%limit,b%diagonal, &
            lowest_pair_index,highest_pair_index,b%selected,b%vectors, &
            b%width,eigenvalue_tolerance,coefficient_tolerance,residual_tolerance, &
            b%budget,b%work,b%length,b%scratch,b%integer_size, &
            solve_high_end,iteration_count,matrix_vector_product_count,davidson_status)
        if (.not. b%disk) deallocate(hamiltonian_values,matrix_partner_indices,stored_segment_end_offsets)
        deallocate(b%diagonal,b%scratch,b%selected)
        write (summary_output_unit, *) " ", iteration_count, " iterations;"
        write (summary_output_unit, *) " ", matrix_vector_product_count, " matrix-vector multiplies."

        if (davidson_status /= 0) then
            write(error_unit, '(a,i0)') "Davidson failed, davidson_status = ", davidson_status
            stop 1, quiet=.true.
        end if
    end subroutine solve_iterative

    subroutine select_levels(b,block_two_j_plus_one,block_parity_sign)
        type(ci_block), intent(inout) :: b
        integer, intent(out) :: block_two_j_plus_one,block_parity_sign
        integer :: eigenvalue_offset, selected_level_index, source_position, selected_position
        integer :: level_index, component_csf_index, dominant_csf_index
        real(real64) :: dominant_amplitude_magnitude, amplitude_magnitude

        if (csf_count == 1) then
            write (summary_output_unit, *) "Trivial eigenvalue problem."

            ! The one-CSF state has unit amplitude and zero energy relative to the block shift.

            allocate(shifted_eigenvalues(1))
            allocate(csf_mixing_coefficients(1))
            shifted_eigenvalues(1) = 0.0_real64
            csf_mixing_coefficients(1) = 1.0_real64

        else
            ! Both solvers return an ordered span. Gather by original root number
            ! without overwriting the source columns, including for full permutations.
            eigenvalue_offset = csf_count*b%roots
            allocate(shifted_eigenvalues(active_level_count))
            allocate(csf_mixing_coefficients(int(csf_count,int64)*active_level_count))
            do selected_level_index = 1, active_level_count
                source_position = active_level_indices(selected_level_index)-b%first
                shifted_eigenvalues(selected_level_index) = b%work(eigenvalue_offset+source_position+1)
                source_position = source_position*csf_count
                selected_position = (selected_level_index-1)*csf_count
                csf_mixing_coefficients(selected_position+1:selected_position+csf_count) = &
                    b%work(source_position+1:source_position+csf_count)
            end do
            deallocate(b%work)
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
    end subroutine select_levels

end module ci_block_solution
