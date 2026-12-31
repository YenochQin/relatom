! The coordinator solves and checks the original shifted operator before
! releasing results. Workers serve products in the same sequence.
module mpi_davidson
    use iso_fortran_env, only: int64, real64, error_unit
    use ieee_arithmetic, only: ieee_is_finite
    use davidson_callbacks, only: davidson_matrix_vector_operator
    use davidson_eigensolver, only: solve_davidson_eigenpairs
    use mpi_state, only: mpi_rank, mpi_comm_world, mpi_bcast, mpi_integer, mpi_reduce, mpi_max
    use mpi_davidson_exchange, only: broadcast_values, check_mpi
    use mpi_davidson_transport, only: product_session, batch_workspace, verify_roots, allocate_davidson_workspace
    use solver_dimensions, only: davidson_options
    use mpi_io_errors, only: fail_input_io_mpi
    implicit none (type, external)
    private
    public :: mpi_davidson_session, allocate_davidson_workspace, check_block_parameters

    type, extends(product_session) :: mpi_davidson_session
    contains
        procedure :: solve => solve_mpi_davidson
    end type
contains
    subroutine check_block_parameters(parameters)
        integer, intent(in) :: parameters(:)
        integer :: expected(size(parameters)), status
        if (mpi_rank == 0) expected = parameters
        call mpi_bcast(expected, size(expected), mpi_integer, 0, mpi_comm_world, status)
        call check_mpi(status, "Davidson block parameters")
        if (any(parameters /= expected)) call fail_input_io_mpi(0, -1, "Inconsistent Davidson block parameters")
    end subroutine

    ! The application requests the complete span from the chosen spectrum end.
    ! Workspace starts with the trial columns and returns columns followed by energies.
    subroutine solve_mpi_davidson(self, multiply, block_index, storage, diagonal, roots, limit, width, budget, &
        workspace, iterations, products, status, high_end, tolerance, options)
        class(mpi_davidson_session), intent(out) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: block_index, storage, roots, limit, width, budget
        real(real64), intent(in), contiguous :: diagonal(:)
        real(real64), intent(inout), contiguous :: workspace(:)
        integer, intent(out) :: iterations, products, status
        logical, optional, intent(in) :: high_end
        real(real64), optional, intent(in) :: tolerance
        type(davidson_options), optional, intent(in) :: options
        type(davidson_options) :: settings

        integer :: n, low, high, initial_count, allocation_status, mpi_status, local_status, stage, column
        type(batch_workspace) :: batch
        integer :: header(7), packed_size, first
        real(real64) :: energy_tol, coefficient_tol, residual_tol, residual
        logical :: upper, solved_high_end
        character(12), parameter :: stages(3) = [character(12) :: "preparation", "iteration", "verification"]

        n = size(diagonal)
        upper = .false.
        if (present(high_end)) upper = high_end
        call check_block_parameters([block_index, storage, n, roots, limit, width, budget, merge(1,0,upper)])
        call self%open(block_index,n,max(roots,width))
        iterations = 0
        products = 0
        stage = 1
        local_status = 0
        if (roots < 1 .or. roots > limit .or. (roots == limit .and. limit < n) .or. limit > n .or. &
            width < 1 .or. width > roots .or. &
            budget < 1 .or. int(n,int64)*limit > huge(0)) local_status = 128
        if (local_status == 0) then
            if (size(workspace,kind=int64) > huge(0)) local_status = 512
            if (size(workspace,kind=int64) < (int(n,int64)+1)*roots) local_status = 512
            if (mpi_rank == 0 .and. size(workspace,kind=int64) < (2_int64*n+2_int64*limit+10)*limit+roots) &
                local_status = 512
        end if
        if (local_status == 0) then
            call self%prepare(batch,limit,roots,allocation_status)
            if (mpi_rank==0 .and. allocation_status==0) then
                if (.not. all(ieee_is_finite(diagonal))) local_status = 8192
                do column = 1, roots
                    first = (column-1)*n+1
                    if (.not. all(ieee_is_finite(workspace(first:first+n-1)))) then
                        local_status = 8192
                    else if (norm2(workspace(first:first+n-1)) <= tiny(1.0_real64)) then
                        local_status = 8192
                    end if
                end do
            end if
            if (allocation_status /= 0) local_status = 512
        end if
        call mpi_reduce(local_status, status, 1, mpi_integer, mpi_max, 0, self%communicator, mpi_status)
        call check_mpi(mpi_status, "Davidson preparation")
        if (mpi_rank == 0) then
            if (status /= 0) call report_failure()
        end if
        call mpi_bcast(status, 1, mpi_integer, 0, self%communicator, mpi_status)
        call check_mpi(mpi_status, "Davidson readiness")
        if (status /= 0) return

        packed_size = (n+1)*roots
        if (mpi_rank == 0) then
            low = merge(n-roots+1,1,upper)
            high = merge(n,roots,upper)
            initial_count = roots
            if (present(options)) settings = options
            energy_tol = settings%eigenvalue_tolerance
            coefficient_tol = settings%coefficient_tolerance
            residual_tol = settings%residual_tolerance
            if (present(tolerance)) residual_tol = tolerance
            stage = 2
            call solve_davidson_eigenpairs(multiply, n, limit, diagonal, low, high, batch%selected, initial_count, width, &
                energy_tol, coefficient_tol, residual_tol, budget, workspace, size(workspace), &
                batch%scratch, size(batch%scratch), &
                solved_high_end, iterations, products, status, context=self)
            if (status == 0) then
                stage = 3
                if (.not. all(ieee_is_finite(workspace(:packed_size)))) status = -1002
                if (solved_high_end .neqv. upper) status = -1003
            end if
            ! Reapply the original shifted operator before phasing or damping. This
            ! verification does not count against the iteration budget.
            if (status == 0) then
                call self%apply(multiply, verify_roots, n, roots, workspace(1:roots*n), batch%images)
                if (self%product_status /= 0) status = self%product_status
            end if
            if (status == 0) then
                do column = 1, roots
                    first = (column-1)*n+1
                    batch%images(:,column) = batch%images(:,column) - workspace(n*roots+column)*workspace(first:first+n-1)
                    residual = norm2(batch%images(:,column))
                    call self%verify_root(merge(n-column+1,column,upper),residual,residual_tol,status)
                end do
            end if
            if (status /= 0) call report_failure()
            call self%complete(status,iterations,products)
        else
            call self%serve(multiply,batch%images,header)
            status = header(5)
            iterations = header(6)
            products = header(7)
        end if
        if (status == 0) call broadcast_values(workspace, int(packed_size,int64))
    contains
        subroutine report_failure()
            write(error_unit,'(a,i0,3a,i0)') "Davidson failed block=", block_index, " stage=", trim(stages(stage)), &
                " status=", status
            flush(error_unit)
        end subroutine
    end subroutine
end module mpi_davidson
