! Solve a shifted CI block. Keep the restart stream after the last local row.
module diagonalize_hamiltonian_block_interface
    use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
    use solver_dimensions, only: davidson_options
    use ci_storage_plan, only: ci_choice,choose_ci_storage,report_ci_storage,ci_timer
    use solver_memory, only: eigensolver_plan, local_packed_count, direct => ci_direct, disk => ci_disk, &
        sparse => ci_sparse, dense => ci_dense
    use mpi_solver_memory, only: check_mpi_solver
    use mpi_davidson_checks, only: diagnostics_enabled
    use calculation_file_units, only: summary_output_unit
    use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
    use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
        matrix_partner_indices
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_indices, active_level_count, highest_active_level_index
    use mpi_state, only: mpi_process_count, mpi_rank
    use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
    use mpi_utilities, only: allreduce_mpi_real_sum
    use mpi_initial_eigenvectors, only: estimate_mpi_initial_eigenvectors, allocate_packed, solve_mpi_packed
    use mpi_davidson, only: mpi_davidson_session, allocate_davidson_workspace, check_block_parameters
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use davidson_eigensolver, only: davidson_matrix_vector_operator
    use initialize_sparse_eigenvectors_interface, only: initialize_sparse_eigenvectors
    use initialize_dense_eigenvectors_interface, only: initialize_dense_eigenvectors
    use multiply_sparse_hamiltonian_interface, only: multiply_sparse_hamiltonian
    use multiply_restart_hamiltonian_interface, only: multiply_restart_hamiltonian
    use ci_restart_rows, only: begin_restart_block, read_restart_column
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
    use blas_lapack_interfaces, only: dlamch
    implicit none (type, external)
    private
    public :: diagonalize_hamiltonian_block
contains
    subroutine diagonalize_hamiltonian_block(block_two_j_plus_one, block_parity_sign, max_rank_stored_element_count, &
        options, per_rank_matrix_element_limit, block_index)
        integer, intent(out) :: block_two_j_plus_one, block_parity_sign
        integer(int64), intent(in) :: max_rank_stored_element_count
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: per_rank_matrix_element_limit
        integer, optional, intent(in) :: block_index

        type(mpi_davidson_session) :: session
        procedure(davidson_matrix_vector_operator), pointer :: multiply
        integer :: n, block_number, storage, first, roots, limit, width, budget, iterations, products, status
        integer :: level, source, destination, dominant, initial_order
        type(ci_choice) :: choice
        type(ci_timer) :: timer
        integer(int64) :: entries
        logical :: checks
        real(real64), allocatable :: workspace(:), diagonal(:)
        character(48) :: description

        n = csf_count
        initial_order = options%initial_order(n)
        block_number = 1
        if (present(block_index)) block_number = block_index
        call check_block_parameters([block_number,n,active_level_count,highest_active_level_index, &
            options%direct_diagonalization_limit,initial_order,options%extra_subspace_columns])
        call check_block_parameters(active_level_indices(:active_level_count))
        if (active_level_count < 1 .or. any(active_level_indices(:active_level_count) < 1) .or. &
            highest_active_level_index /= maxval(active_level_indices(:active_level_count)) .or. &
            highest_active_level_index > initial_order) call fail_input_io_mpi(0,-1,"Invalid CI root selection")
        if (mpi_rank == 0) write(output_unit,'(a)') "Diagonalizing Hamiltonian block"
        first = 1
        limit = 0
        choice = choose_ci_storage(n,options%direct_diagonalization_limit,max_rank_stored_element_count, &
            per_rank_matrix_element_limit,.true.,mpi_process_count)
        storage = choice%storage
        if (storage == direct) then
            first = minval(active_level_indices(:active_level_count))
        else
            select case(storage)
            case(disk)
                description = "matrix stored on disc;"
                multiply => multiply_restart_hamiltonian
            case(sparse)
                description = "sparse matrix stored in memory"
                multiply => multiply_mpi_sparse_matrix
            case(dense)
                description = "full matrix stored in memory"
                multiply => multiply_sparse_hamiltonian
            case default
                call fail_input_io_mpi(0,-1,"Invalid CI storage dimensions")
            end select
            limit = options%subspace_limit(n,highest_active_level_index)
            if (mpi_rank == 0) then
                write(summary_output_unit,*) "solve_davidson_eigenpairs routine selected for eigenvalue problem;"
                write(summary_output_unit,*) trim(description)
                write(output_unit,*) trim(description)
            end if
        end if
        call check_block_parameters([storage])
        roots = highest_active_level_index-first+1
        entries = stored_matrix_element_count
        if (storage == dense) entries = local_packed_count(n,mpi_rank,mpi_process_count)
        checks = .false.
        if (limit > 0) checks = diagnostics_enabled()
        call report_ci_storage(choice,block_number,n,mpi_rank,mpi_process_count,stored_matrix_element_count, &
            roots,active_level_count,options,checks)
        call check_mpi_solver(eigensolver_plan(n,roots,active_level_count,storage,entries,options, &
            .true.,mpi_rank == 0,checks,.false.,.true.),block_number)
        call timer%start(block_number,mpi_rank)
        call allocate_davidson_workspace(n, roots, limit, workspace)
        if (storage == disk) then
            ! Form the diagonal and leading estimate in a single full pass.
            call initialize_sparse_eigenvectors(initial_order,n,roots,workspace,hamiltonian_energy_shift, &
                block_number,diagonal)
            call timer%mark("disk_load_and_guess")
        else
            call load_matrix(storage, n, diagonal)
            call timer%mark("load")
        end if
        if (n == 1) then
            if (mpi_rank == 0) write(summary_output_unit,*) "Trivial eigenvalue problem."
            workspace = [1.0_real64,0.0_real64]
        else if (storage == direct) then
            if (mpi_rank == 0) then
                write(output_unit,*) "LAPACK routine DSPEVX selected for eigenvalue problem."
                write(summary_output_unit,*) "LAPACK routine DSPEVX selected for eigenvalue problem."
            end if
            call allreduce_mpi_real_sum(hamiltonian_values, size(hamiltonian_values))
            call solve_mpi_packed(hamiltonian_values,n,n,first,roots,2*dlamch("S"),workspace,block_number)
        else
            call allreduce_mpi_real_sum(diagonal, n)
            select case (storage)
            case (sparse)
                call estimate_mpi_initial_eigenvectors(initial_order,n,roots,workspace,hamiltonian_values, &
                    stored_segment_end_offsets,matrix_partner_indices,block_number)
            case (dense)
                call initialize_dense_eigenvectors(initial_order,n,roots,workspace,hamiltonian_values,block_number)
            end select
            call timer%mark(merge("reduce_diagonal","reduce_and_init",storage == disk))
            width = options%expansion_width(roots,storage==disk)
            budget = options%ci_iteration_limit(n,roots)
            if (mpi_rank == 0) call options%report_block(n,roots,limit,width,budget)
            call session%solve(multiply, block_number, storage, diagonal, roots, limit, width, budget, workspace, &
                iterations, products, status, report=.true.,options=options)
            if (status /= 0) then
                call abort_input_mpi()
                return
            end if
            if (mpi_rank == 0) then
                write(summary_output_unit,*) iterations, " iterations;"
                write(summary_output_unit,*) products, " matrix-vector multiplies."
            end if
        end if
        call timer%mark(merge("direct   ","davidson ",storage == direct))
        if (storage /= disk) deallocate(hamiltonian_values)
        if (storage == sparse) deallocate(matrix_partner_indices,stored_segment_end_offsets)

        ! Gather by original root number, including gaps and nonmonotone selections.
        ! All ranks need the same oriented columns for the second prerun stage.
        allocate(shifted_eigenvalues(active_level_count),csf_mixing_coefficients(int(n,int64)*active_level_count),stat=status)
        if (status /= 0) call fail_input_io_mpi(status,-1,"CI selected eigenpairs")
        do level = 1,active_level_count
            source = (active_level_indices(level)-first)*n
            destination = (level-1)*n
            shifted_eigenvalues(level) = workspace(n*roots+active_level_indices(level)-first+1)
            dominant = maxloc(abs(workspace(source+1:source+n)),dim=1)
            block_two_j_plus_one = csf_total_j_code(dominant)
            block_parity_sign = csf_parity_code(dominant)
            csf_mixing_coefficients(destination+1:destination+n) = &
                sign(1.0_real64,workspace(source+dominant))*workspace(source+1:source+n)
        end do
        call timer%mark("select")
    end subroutine

    ! All paths consume the same validated restart rows and subtract the shift once.
    subroutine load_matrix(storage, n, diagonal)
        integer, intent(in) :: storage, n
        real(real64), allocatable, intent(out) :: diagonal(:)
        real(real64), allocatable :: values(:)
        integer, allocatable :: partners(:)
        integer(int64) :: offset, length
        integer :: column, count, status

        call begin_restart_block(n)
        allocate(values(n),partners(n),diagonal(n),stat=status)
        if (status /= 0) call fail_input_io_mpi(status,-1,"CI column allocation")
        diagonal = 0
        select case (storage)
        case (direct)
            call allocate_packed(n, hamiltonian_values)
        case (sparse)
            allocate(hamiltonian_values(stored_matrix_element_count), matrix_partner_indices(stored_matrix_element_count), &
                stored_segment_end_offsets(0:n),stat=status)
            if (status /= 0) call fail_input_io_mpi(status,-1,"CI sparse allocation")
            stored_segment_end_offsets = 0
        case (dense)
            length = local_packed_count(n,mpi_rank,mpi_process_count)
            allocate(hamiltonian_values(length),stat=status)
            if (status /= 0) call fail_input_io_mpi(status,-1,"CI packed allocation")
            hamiltonian_values = 0
        end select
        offset = 0
        do column = mpi_rank+1,n,mpi_process_count
            call read_restart_column(column,count,values,partners)
            values(count) = values(count)-hamiltonian_energy_shift
            diagonal(column) = values(count)
            select case (storage)
            case (sparse)
                if (offset+count > stored_matrix_element_count) call fail_input_io_mpi(0,-1,"CI sparse row overflow")
                hamiltonian_values(offset+1:offset+count) = values(:count)
                matrix_partner_indices(offset+1:offset+count) = partners(:count)
                offset = offset+count
                stored_segment_end_offsets(column) = offset
            case (direct,dense)
                if (storage == direct) offset = int(column,int64)*(column-1)/2
                hamiltonian_values(offset+partners(:count)) = values(:count)
                offset = offset+column
            end select
        end do
        if (storage == sparse) then
            if (offset /= stored_matrix_element_count) call fail_input_io_mpi(0,-1,"Incomplete CI sparse storage")
        end if
    end subroutine
end module diagonalize_hamiltonian_block_interface
