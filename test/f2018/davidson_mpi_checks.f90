! Exercise the same five-root, 70-column workspace and restart schedule as MPI CI.
program davidson_mpi_checks
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use mpi_davidson_checks, only: broadcast_values
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_rank, mpi_process_count
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use ci_davidson_checks, only: select_davidson_checks
    use davidson_eigensolver, only: davidson_basis_check, solve_davidson_eigenpairs
    implicit none (type, external)

    integer, parameter :: n=140, roots=5, limit=70, packed=(n+3)*roots
    integer, parameter :: real_size=limit*(2*n+2*limit+10)+roots, integer_size=6*limit+roots
    integer :: status, column, position, attempt, initial_count, low, high, block_size, budget, iterations, products
    integer :: baseline_products, selected(limit), scratch(integer_size)
    real(real64) :: diagonal(n), workspace(real_size+1), baseline(packed), basis(2,2), cached(2,2)
    real(real64) :: energy_tol, coefficient_tol, residual_tol
    real(real64) :: payload(10)
    logical :: high_end
    procedure(davidson_basis_check), pointer :: inspect

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world, mpi_rank, status)
    call mpi_comm_size(mpi_comm_world, mpi_process_count, status)
    if (mpi_process_count /= 2) error stop "expected two ranks"
    ! Force three chunks, with a short final chunk and sentinels on both sides.
    payload = -1.0_real64
    if (mpi_rank == 0) payload(2:9) = [(real(column,real64), column=1,8)]
    call broadcast_values(payload(2:9), 8_int64, chunk_limit=3)
    if (any(abs(payload-[-1.0_real64, (real(column,real64), column=1,8), -1.0_real64]) > 0.0_real64)) &
        error stop "segmented broadcast"
    call select_davidson_checks(inspect)
    if (.not. associated(inspect)) error stop "diagnostics not enabled"
    allocate(hamiltonian_values(2*n), matrix_partner_indices(2*n), stored_segment_end_offsets(0:n))

    ! H = I. Rank 1 has a doubled second column. Cache defects have singular values 3 and 4.
    stored_segment_end_offsets = 0
    stored_segment_end_offsets(mpi_rank+1) = 1
    hamiltonian_values(1) = 1.0_real64
    matrix_partner_indices(1) = mpi_rank+1
    basis = 0.0_real64
    basis(1,1) = 1.0_real64
    basis(2,2) = real(mpi_rank+1,real64)
    cached = reshape([1,3,4,1],[2,2])
    call inspect(multiply_mpi_sparse_matrix,"probe",0,2,2,1,.false.,basis,cached)
    if (abs(basis(2,2)-real(mpi_rank+1,real64)) > 0.0_real64) error stop "diagnostic changed rank-local input"

    ! Distribute a symmetric tridiagonal matrix by column. Force two restarts and
    ! a limit return just beyond the diagnostic window, with a guard after the workspace.
    position = 0
    do column = mpi_rank+1,n,mpi_process_count
        if (column > 1) then
            position = position+1
            hamiltonian_values(position) = -1.0_real64
            matrix_partner_indices(position) = column-1
        end if
        position = position+1
        hamiltonian_values(position) = 2.0_real64
        matrix_partner_indices(position) = column
        stored_segment_end_offsets(column) = position
    end do
    do attempt = 1, 2
        if (attempt == 1) nullify(inspect)
        if (attempt == 2) call select_davidson_checks(inspect)
        workspace = 0.0_real64
        workspace(real_size+1) = -123.0_real64
        initial_count = roots+1
        do column = 1,initial_count
            workspace((column-1)*n+column) = 1.0_real64
        end do
        diagonal = 2.0_real64
        selected = 0
        scratch = 0
        low = 1
        high = roots
        block_size = 1
        budget = 101
        energy_tol = 1.0e-17_real64
        coefficient_tol = 1.0e-9_real64
        residual_tol = 0.0_real64
        call solve_davidson_eigenpairs(multiply_mpi_sparse_matrix,n,limit,diagonal,low,high,selected,initial_count, &
            block_size,energy_tol,coefficient_tol,residual_tol,budget,workspace,real_size,scratch,integer_size, &
            high_end,iterations,products,status,report_residuals=(mpi_rank==0 .and. attempt==2),check_basis=inspect)
        if (status /= 2048 .or. iterations /= budget) error stop "expected iteration limit"
        if (abs(workspace(real_size+1)+123.0_real64) > 0.0_real64) error stop "Ritz workspace overrun"
        if (attempt == 1) then
            baseline = workspace(:packed)
            baseline_products = products
        else
            if (products /= baseline_products .or. any(transfer(baseline,0_int64,packed) /= &
                transfer(workspace(:packed),0_int64,packed))) error stop "diagnostics changed solver results"
        end if
    end do
    call mpi_finalize(status)
    if (mpi_rank == 0) print *, "PASS Davidson MPI diagnostics"
end program davidson_mpi_checks
