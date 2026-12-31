module ci_block_solution
    use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
    use solver_dimensions, only: davidson_options
    use ci_storage_plan, only: ci_choice,choose_ci_storage
    use solver_memory, only: local_packed_count, direct => ci_direct, disk => ci_disk, &
        sparse => ci_sparse, dense => ci_dense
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
    public :: plan_block, load_block, solve_direct, initial_basis, solve_iterative, select_levels

    type, public :: ci_block
        type(ci_choice) :: choice
        integer :: n,initial,number,first,roots,limit,storage
        integer(int64) :: entries
        procedure(davidson_matrix_vector_operator), pointer, nopass :: multiply
        real(real64), allocatable :: work(:),diagonal(:)
    end type
contains
    subroutine plan_block(b,max_rank_stored_element_count,options,per_rank_matrix_element_limit,block_index)
        type(ci_block), intent(out) :: b
        integer(int64), intent(in) :: max_rank_stored_element_count
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: per_rank_matrix_element_limit
        integer, optional, intent(in) :: block_index
        character(48) :: description

        b%n = csf_count
        b%initial = options%initial_order(b%n)
        b%number = 1
        if (present(block_index)) b%number = block_index
        call check_block_parameters([b%number,b%n,active_level_count,highest_active_level_index, &
            options%direct_diagonalization_limit,b%initial,options%extra_subspace_columns])
        call check_block_parameters(active_level_indices(:active_level_count))
        if (active_level_count < 1 .or. any(active_level_indices(:active_level_count) < 1) .or. &
            highest_active_level_index /= maxval(active_level_indices(:active_level_count)) .or. &
            highest_active_level_index > b%initial) call fail_input_io_mpi(0,-1,"Invalid CI root selection")
        if (mpi_rank == 0) write(output_unit,'(a)') "Diagonalizing Hamiltonian block"
        b%first = 1
        b%limit = 0
        b%choice = choose_ci_storage(b%n,options%direct_diagonalization_limit,max_rank_stored_element_count, &
            per_rank_matrix_element_limit,.true.,mpi_process_count)
        b%storage = b%choice%storage
        if (b%storage == direct) then
            b%first = minval(active_level_indices(:active_level_count))
        else
            select case(b%storage)
            case(disk)
                description = "matrix stored on disc;"
                b%multiply => multiply_restart_hamiltonian
            case(sparse)
                description = "sparse matrix stored in memory"
                b%multiply => multiply_mpi_sparse_matrix
            case(dense)
                description = "full matrix stored in memory"
                b%multiply => multiply_sparse_hamiltonian
            case default
                call fail_input_io_mpi(0,-1,"Invalid CI storage dimensions")
            end select
            b%limit = options%subspace_limit(b%n,highest_active_level_index)
            if (mpi_rank == 0) then
                write(summary_output_unit,*) "solve_davidson_eigenpairs routine selected for eigenvalue problem;"
                write(summary_output_unit,*) trim(description)
                write(output_unit,*) trim(description)
            end if
        end if
        call check_block_parameters([b%storage])
        b%roots = highest_active_level_index-b%first+1
        b%entries = stored_matrix_element_count
        if (b%storage == dense) b%entries = local_packed_count(b%n,mpi_rank,mpi_process_count)
    end subroutine plan_block

    subroutine load_block(b)
        type(ci_block), intent(inout) :: b

        call allocate_davidson_workspace(b%n, b%roots, b%limit, b%work)
        if (b%storage == disk) then
            ! Form the b%diagonal and leading estimate in a single full pass.
            call initialize_sparse_eigenvectors(b%initial,b%n,b%roots,b%work,hamiltonian_energy_shift, &
                b%number,b%diagonal)
        else
            call load_matrix(b%storage, b%n, b%diagonal)
        end if
    end subroutine load_block

    subroutine solve_direct(b)
        type(ci_block), intent(inout) :: b

        if (b%n == 1) then
            if (mpi_rank == 0) write(summary_output_unit,*) "Trivial eigenvalue problem."
            b%work = [1.0_real64,0.0_real64]
        else if (b%storage == direct) then
            if (mpi_rank == 0) then
                write(output_unit,*) "LAPACK routine DSPEVX selected for eigenvalue problem."
                write(summary_output_unit,*) "LAPACK routine DSPEVX selected for eigenvalue problem."
            end if
            call allreduce_mpi_real_sum(hamiltonian_values, size(hamiltonian_values))
            call solve_mpi_packed(hamiltonian_values,b%n,b%n,b%first,b%roots,2*dlamch("S"),b%work,b%number)
        end if
    end subroutine solve_direct

    subroutine initial_basis(b)
        type(ci_block), intent(inout) :: b

        call allreduce_mpi_real_sum(b%diagonal, b%n)
        select case (b%storage)
        case (sparse)
            call estimate_mpi_initial_eigenvectors(b%initial,b%n,b%roots,b%work,hamiltonian_values, &
                stored_segment_end_offsets,matrix_partner_indices,b%number)
        case (dense)
            call initialize_dense_eigenvectors(b%initial,b%n,b%roots,b%work,hamiltonian_values,b%number)
        end select
    end subroutine initial_basis

    subroutine solve_iterative(b,options)
        type(ci_block), intent(inout) :: b
        type(davidson_options), intent(in) :: options
        type(mpi_davidson_session) :: session
        integer :: width,budget,iterations,products,status

        width = options%expansion_width(b%roots,b%storage==disk)
        budget = options%ci_iteration_limit(b%n,b%roots)
        if (mpi_rank == 0) call options%report_block(b%n,b%roots,b%limit,width,budget)
        call session%solve(b%multiply, b%number, b%storage, b%diagonal, b%roots, b%limit, width, budget, b%work, &
            iterations, products, status,options=options)
        if (status /= 0) then
            call abort_input_mpi()
            return
        end if
        if (mpi_rank == 0) then
            write(summary_output_unit,*) iterations, " iterations;"
            write(summary_output_unit,*) products, " matrix-vector multiplies."
        end if
    end subroutine solve_iterative

    subroutine select_levels(b,block_two_j_plus_one,block_parity_sign)
        type(ci_block), intent(inout) :: b
        integer, intent(out) :: block_two_j_plus_one,block_parity_sign
        integer :: level,source,destination,dominant,status

        if (b%storage /= disk) deallocate(hamiltonian_values)
        if (b%storage == sparse) deallocate(matrix_partner_indices,stored_segment_end_offsets)

        ! Gather by original root number, including gaps and nonmonotone selections.
        ! All ranks need the same oriented columns for the second prerun stage.
        allocate(shifted_eigenvalues(active_level_count),csf_mixing_coefficients(int(b%n,int64)*active_level_count),stat=status)
        if (status /= 0) call fail_input_io_mpi(status,-1,"CI selected eigenpairs")
        do level = 1,active_level_count
            source = (active_level_indices(level)-b%first)*b%n
            destination = (level-1)*b%n
            shifted_eigenvalues(level) = b%work(b%n*b%roots+active_level_indices(level)-b%first+1)
            dominant = maxloc(abs(b%work(source+1:source+b%n)),dim=1)
            block_two_j_plus_one = csf_total_j_code(dominant)
            block_parity_sign = csf_parity_code(dominant)
            csf_mixing_coefficients(destination+1:destination+b%n) = &
                sign(1.0_real64,b%work(source+dominant))*b%work(source+1:source+b%n)
        end do
    end subroutine select_levels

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
end module ci_block_solution
