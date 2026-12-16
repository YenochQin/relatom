! The full operator stays independent of the caller's preconditioner diagonal.
module lifecycle_matrix
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use davidson_eigensolver, only: solve_davidson_eigenpairs
#ifdef CHECK_MPI
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_utilities, only: allreduce_mpi_real_sum
#endif
    implicit none (type, external)
    integer, parameter :: n = 6, roots = 2, real_size = (4*n+11)*n+roots
#ifndef CHECK_MPI
    integer, parameter :: mpi_rank = 0, mpi_process_count = 1
#endif
    real(real64) :: matrix(n,n)
    integer :: calls
    character(16) :: scenario
contains
    subroutine product(order, width, vectors, images)
        integer, intent(in) :: order, width
        real(real64), intent(in) :: vectors(order,width)
        real(real64), intent(inout) :: images(order,width)
        integer :: row

        calls = calls+1
        images = 0
        do row = mpi_rank+1, order, mpi_process_count
            images(row,:) = matmul(matrix(row,:),vectors)
        end do
#ifdef CHECK_MPI
        call allreduce_mpi_real_sum(images,order*width)
#endif
        if ((scenario == "bad_first" .and. calls == 1) .or. &
            (scenario == "bad_expand" .and. calls == 3)) images(1,1) = ieee_value(0.0_real64,ieee_quiet_nan)
        if (calls == 1 .and. scenario == "perturbed") images(1,1) = images(1,1)-0.25_real64
        if (calls == 1 .and. scenario == "nested" .and. mpi_rank == 0) call inner_solve()
    end subroutine product

    ! A local solve must not overwrite the outer solve's two-root selection
    ! or dispatch any extra collectives on the outer communicator.
    subroutine inner_solve()
        real(real64) :: diagonal(n), work(real_size), energy_tol, coefficient_tol, residual_tol
        integer :: j, low, high, initial, width, budget, selection(n), scratch(6*n+1), iterations, products, status
        logical :: upper

        do j = 1,n
            diagonal(j) = matrix(j,j)
        end do
        work = 0
        work(1) = 1
        work(n+2) = 1
        low = 1
        high = 1
        initial = 2
        width = 1
        budget = 8
        energy_tol = 1.e-17_real64
        coefficient_tol = 1.e-9_real64
        residual_tol = 1.e-9_real64
        call solve_davidson_eigenpairs(local_product,n,n,diagonal,low,high,selection,initial,width,energy_tol, &
            coefficient_tol,residual_tol,budget,work,size(work),scratch,size(scratch),upper,iterations,products,status)
        if (status /= 0 .or. abs(work(n+1)-1)>1.e-12_real64) error stop "inner root"
    end subroutine

    subroutine local_product(order, width, vectors, images)
        integer, intent(in) :: order, width
        real(real64), intent(in) :: vectors(order,width)
        real(real64), intent(inout) :: images(order,width)
        images = matmul(matrix,vectors)
    end subroutine
end module lifecycle_matrix

program davidson_lifecycle
    use lifecycle_matrix
    use iso_fortran_env, only: int64
#ifdef CHECK_MPI
    use mpi_state, only: mpi_init, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_finalize
    use mpi_davidson, only: mpi_davidson_session
#endif
    implicit none (type, external)
    real(real64) :: reference((n+1)*roots), workspace(real_size), diagonal(n)
    real(real64), parameter :: probes(*) = [0.5_real64,0.1_real64,1.e-20_real64]
    integer :: column, iterations, products, status, probe, requested_roots, first
#ifdef CHECK_MPI
    type(mpi_davidson_session) :: session
    integer :: mpi_status
    call mpi_init(mpi_status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,mpi_status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,mpi_status)
#endif
    matrix = 0
    do column = 1,n
        matrix(column,column) = real(column,real64)
    end do
    call run("clean",0)
    reference = workspace(:size(reference))
    if (any(abs(reference(n*roots+1:)-[1,2])>1.e-12_real64)) error stop "wrong baseline roots"
#ifdef CHECK_MPI
    call run("missing",8192)
#else
    call run("missing",-1000)
#endif
    call run("short",512)
    call run("bad_seed",8192)
    call run("bad_diag",8192)
    call run("bad_tol",8192)
    call run("bad_first",-1002)
    if (calls /= 1 .or. iterations /= 0 .or. products /= 0) error stop "failed initial product counted"
    call run("perturbed",-1004)
    call run("recovered",0)
    if (any(transfer(reference,0_int64,size(reference)) /= &
        transfer(workspace(:size(reference)),0_int64,size(reference)))) error stop "failed solve contaminated next solve"
    call run("nested",0)
    if (any(transfer(reference,0_int64,size(reference)) /= &
        transfer(workspace(:size(reference)),0_int64,size(reference)))) error stop "nested solve contaminated outer solve"
    ! Switch from the two-root diagonal A to a one-root coupled B. Its
    ! nonzero residual requires a correction and another product batch.
    matrix(1,3) = 0.5_real64
    matrix(3,1) = matrix(1,3)
    matrix(3,4) = -0.25_real64
    matrix(4,3) = matrix(3,4)
    call run("bad_expand",-1002,1)
    if (calls /= 3 .or. iterations /= 1 .or. products /= 2) error stop "failed expansion counted"
    call run("limited",2048,1)
    if (iterations /= 1 .or. products /= 3) error stop "limit counts"
    call recover()
    do probe = 1,size(probes)
        matrix(1,1) = probes(probe)
        requested_roots = merge(2,1,probe==size(probes))
        call run("precondition",0,requested_roots)
        if (iterations < 2) error stop "missing preconditioning step"
        do column = 1,n
            if (transfer(diagonal(column),0_int64) /= transfer(matrix(column,column),0_int64)) &
                error stop "preconditioner changed input diagonal"
        end do
        do column = 1,requested_roots
            first = (column-1)*n+1
            associate (v => workspace(first:first+n-1), energy => workspace(n*requested_roots+column))
                if (abs(norm2(v)-1) > 1.e-12_real64 .or. norm2(matmul(matrix,v)-energy*v) >= 1.e-9_real64) &
                    error stop "incorrect coupled root"
            end associate
        end do
    end do
    call recover()
#ifdef CHECK_MPI
    call mpi_finalize(mpi_status)
#endif
contains
    subroutine recover()
        real(real64) :: saved(n,n)
        integer :: j
        saved = matrix
        matrix = 0
        do j = 1,n
            matrix(j,j) = real(j,real64)
        end do
        call run("clean",0)
        if (any(transfer(reference,0_int64,size(reference)) /= &
            transfer(workspace(:size(reference)),0_int64,size(reference)))) error stop "A-B-A changed roots"
        matrix = saved
    end subroutine

    subroutine run(name, expected, requested)
        character(*), intent(in) :: name
        integer, intent(in) :: expected
        integer, optional, intent(in) :: requested
        integer :: j, available, span, budget
        real(real64) :: residual_tol
#ifndef CHECK_MPI
        integer :: low, high, count, width, selected(n), scratch(6*n+roots)
        logical :: upper
        real(real64) :: energy_tol, coefficient_tol
#endif

        span = roots
        if (present(requested)) span = requested
        budget = merge(1,10,name == "limited")
        scenario = name
        calls = 0
        iterations = -77
        products = -88
        workspace = 0
        do j = 1,n
            diagonal(j) = matrix(j,j)
            if (j <= span) workspace((j-1)*n+j) = 1
        end do
        residual_tol = 1.e-9_real64
        if (name == "bad_seed") workspace(1) = ieee_value(0.0_real64,ieee_quiet_nan)
        if (name == "bad_diag") diagonal(1) = ieee_value(0.0_real64,ieee_quiet_nan)
        if (name == "bad_tol") residual_tol = ieee_value(0.0_real64,ieee_quiet_nan)
        available = size(workspace)
        if (name == "short" .and. mpi_rank == mpi_process_count-1) available = 1
#ifdef CHECK_MPI
        if (name == "missing") workspace(:n) = 0
        call session%solve(product,1,2,diagonal,span,n,1,budget,workspace(:available),iterations,products,status, &
            .false.,tolerance=residual_tol)
#else
        low = 1
        high = span
        count = span
        if (name == "missing") count = 0
        width = 1
        energy_tol = 1.e-17_real64
        coefficient_tol = 1.e-9_real64
        call solve_davidson_eigenpairs(product,n,n,diagonal,low,high,selected,count,width,energy_tol, &
            coefficient_tol,residual_tol,budget,workspace,available,scratch,size(scratch),upper,iterations,products,status)
#endif
        if (name == "short" .or. name == "missing" .or. expected == 8192) then
            if (calls /= 0 .or. iterations /= 0 .or. products /= 0) error stop "stale counts on early return"
        end if
        if (status /= expected) then
            print *, name, status, expected
            error stop "unexpected Davidson status"
        end if
    end subroutine run
end program davidson_lifecycle
