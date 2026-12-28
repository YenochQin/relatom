! One Davidson state per solve. Workers only serve product requests, including
! independent checks. The supplied operator already sums the distributed image.
module mpi_davidson
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use davidson_callbacks, only: davidson_context, davidson_matrix_vector_operator
    use davidson_eigensolver, only: solve_davidson_eigenpairs
    use memory_ledger, only: memory_object
    use mpi_state, only: mpi_rank, mpi_comm, mpi_comm_world, mpi_bcast, mpi_integer, mpi_reduce, mpi_max, mpi_wtime
    use mpi_davidson_checks, only: broadcast_values, check_mpi, diagnostics_enabled, compare_batch, basis_errors, spectral_norm
    use solver_dimensions, only: davidson_options, read_davidson_options, davidson_workspace_size
    use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
    implicit none (type, external)
    private
    public :: read_mpi_davidson_options
    public :: mpi_davidson_session, allocate_davidson_workspace, check_block_parameters

    integer, parameter :: finished=0, initialize=2, check_cache=4, verify_roots=5
    character(10), parameter :: purpose_name(2:5) = [character(10) :: "initial", "expand", "cache", "verify"]

    type, extends(davidson_context) :: mpi_davidson_session
        type(memory_object) :: input_storage,reference_storage
        type(mpi_comm) :: communicator
        integer :: block, order, capacity, sequence=0, diagnostic_products=0
        integer :: checked_iterations=0
        real(real64) :: rank_diff=0, broadcast_seconds=0, operator_seconds=0, wait_seconds=0
        real(real64), allocatable :: input(:,:), reference(:,:)
    contains
        procedure :: solve => solve_mpi_davidson
        procedure :: apply => request_product
        procedure :: inspect => inspect_basis
        procedure :: broadcast_input
    end type
contains
    ! Rank zero is the only environment reader. The column allowance is the
    ! only setting that varies between profiles. All other fields use type defaults.
    subroutine read_mpi_davidson_options(options,report)
        logical, optional, intent(in) :: report
        type(davidson_options), intent(out) :: options
        integer :: status

        if (mpi_rank == 0) call read_davidson_options(options,abort_input_mpi,report)
        call mpi_bcast(options%extra_subspace_columns,1,mpi_integer,0,mpi_comm_world,status)
        call check_mpi(status,"Davidson profile")
    end subroutine

    ! Call before any dimension-dependent collective, including the initial estimate.
    subroutine check_block_parameters(parameters)
        integer, intent(in) :: parameters(:)
        integer :: expected(size(parameters)), status
        if (mpi_rank == 0) expected = parameters
        call mpi_bcast(expected, size(expected), mpi_integer, 0, mpi_comm_world, status)
        call check_mpi(status, "Davidson block parameters")
        if (any(parameters /= expected)) call fail_input_io_mpi(0, -1, "Inconsistent Davidson block parameters")
    end subroutine

    ! The serial reverse-communication offsets and BLAS lengths are default integers.
    ! Reject unaddressable workspaces before forming any of those offsets.
    subroutine allocate_davidson_workspace(n, roots, limit, workspace,storage,block)
        type(memory_object), optional, intent(inout) :: storage
        integer, optional, intent(in) :: block
        integer, intent(in) :: n, roots, limit
        real(real64), allocatable, intent(out) :: workspace(:)
        integer :: count, status

        ! Every rank validates the coordinator before workers allocate the shorter result buffer.
        count = davidson_workspace_size(n,roots,limit)
        if (count == 0) call fail_input_io_mpi(0, -1, "Davidson workspace offsets")
        if (mpi_rank /= 0) count = davidson_workspace_size(n,roots,0)
        if (present(storage).and.present(block)) call storage%request('solver_basis',mpi_rank,block,8_int64*count)
        allocate(workspace(count), stat=status)
        if (present(storage)) call storage%acquire(status)
        if (status /= 0) call fail_input_io_mpi(status, -1, "Davidson workspace allocation")
    end subroutine

    ! The application requests the complete span from the chosen spectrum end.
    ! Workspace starts with the trial columns and returns columns followed by energies.
    subroutine solve_mpi_davidson(self, multiply, block_index, storage, diagonal, roots, limit, width, budget, &
        workspace, iterations, products, status, report, high_end, tolerance, options)
        class(mpi_davidson_session), intent(out) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: block_index, storage, roots, limit, width, budget
        real(real64), intent(in), contiguous :: diagonal(:)
        real(real64), intent(inout), contiguous :: workspace(:)
        integer, intent(out) :: iterations, products, status
        logical, intent(in) :: report
        logical, optional, intent(in) :: high_end
        real(real64), optional, intent(in) :: tolerance
        type(davidson_options), optional, intent(in) :: options
        type(davidson_options) :: settings

        integer :: n, low, high, initial_count, allocation_status, mpi_status, local_status, stage, column
        type(memory_object) :: image_storage,integer_storage
        integer(int64) :: batch_bytes
        integer :: header(8), packed_size, first
        integer, allocatable :: selected(:), scratch(:)
        real(real64), allocatable :: images(:,:)
        real(real64) :: energy_tol, coefficient_tol, residual_tol, residual, start
        logical :: upper, solved_high_end
        character(12), parameter :: stages(3) = [character(12) :: "preparation", "iteration", "verification"]

        n = size(diagonal)
        upper = .false.
        if (present(high_end)) upper = high_end
        call check_block_parameters([block_index, storage, n, roots, limit, width, budget, merge(1,0,upper)])
        self%communicator = mpi_comm_world
        self%block = block_index
        self%order = n
        self%capacity = max(roots,width)
        self%checks = diagnostics_enabled()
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
            batch_bytes=8_int64*n*self%capacity
            call self%input_storage%request('davidson_input',mpi_rank,block_index,batch_bytes)
            call image_storage%request('davidson_images',mpi_rank,block_index,batch_bytes)
            allocate(self%input(n,self%capacity), images(n,self%capacity), stat=allocation_status)
            call self%input_storage%acquire(allocation_status)
            call image_storage%acquire(allocation_status)
            if (self%checks .and. allocation_status == 0) then
                call self%reference_storage%request('davidson_reference',mpi_rank,block_index,batch_bytes)
                allocate(self%reference(n,self%capacity), stat=allocation_status)
                call self%reference_storage%acquire(allocation_status)
            end if
            if (mpi_rank == 0 .and. allocation_status == 0) then
                call integer_storage%request('solver_integers',mpi_rank,block_index,4_int64*(7_int64*limit+roots))
                allocate(selected(limit), scratch(6*limit+roots), stat=allocation_status)
                call integer_storage%acquire(allocation_status)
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
            call solve_davidson_eigenpairs(multiply, n, limit, diagonal, low, high, selected, initial_count, width, &
                energy_tol, coefficient_tol, residual_tol, budget, workspace, size(workspace), scratch, size(scratch), &
                solved_high_end, iterations, products, status, report_residuals=report.or.self%checks, context=self)
            if (status == 0) then
                stage = 3
                if (.not. all(ieee_is_finite(workspace(:packed_size)))) status = -1002
                if (solved_high_end .neqv. upper) status = -1003
            end if
            ! Reapply the original shifted operator before phasing or damping. This
            ! extra batch is neither a solver product nor a diagnostic cache check.
            if (status == 0) then
                call self%apply(multiply, verify_roots, n, roots, workspace(1:roots*n), images)
                if (self%product_status /= 0) status = self%product_status
            end if
            if (status == 0) then
                do column = 1, roots
                    first = (column-1)*n+1
                    images(:,column) = images(:,column) - workspace(n*roots+column)*workspace(first:first+n-1)
                    residual = norm2(images(:,column))
                    if (.not. ieee_is_finite(residual) .or. residual >= residual_tol) status = -1004
                    if (report .or. self%checks .or. status /= 0) &
                        write(output_unit,'(a,i0,a,i0,2(a,es23.14e3))') "Davidson verified block=", block_index, &
                            " root=", merge(n-column+1,column,upper), " residual=", residual, " tol=", residual_tol
                end do
            end if
            if (status /= 0) call report_failure()
            header = [finished,self%sequence+1,block_index,n,status,iterations,products,stage]
            call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, mpi_status)
            call check_mpi(mpi_status, "Davidson completion")
            if (self%checks) write(output_unit,'(a,i0,3(a,i0),2(a,es12.4))') "Davidson totals block=", block_index, &
                " products=", products, " diagnostic_products=", self%diagnostic_products, &
                " verification_products=", merge(roots,0,stage==3), " broadcast_s=", self%broadcast_seconds, &
                " operator_s=", self%operator_seconds
        else
            do
                start = mpi_wtime()
                call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, mpi_status)
                call check_mpi(mpi_status, "Davidson request")
                self%wait_seconds = self%wait_seconds + mpi_wtime()-start
                if (any(header(2:4) /= [self%sequence+1,block_index,n])) &
                    call fail_input_io_mpi(0, -1, "Davidson request sequence")
                if (header(1) == finished) exit
                if (header(1) < initialize .or. header(1) > verify_roots .or. header(5) < 1 .or. &
                    header(5) > self%capacity) call fail_input_io_mpi(0, -1, "Davidson request dimensions")
                call execute_batch(self, multiply, header(1), header(5), images, header(6) == 1)
            end do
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

    ! Only rank zero enters this callback. No local address or workspace offset is transmitted.
    subroutine request_product(self, multiply, purpose, n, width, vectors, images)
        class(mpi_davidson_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: purpose, n, width
        real(real64), intent(in) :: vectors(n,width)
        real(real64), intent(inout) :: images(n,width)
        integer :: header(8), status
        logical :: compare

        if (width < 1 .or. width > self%capacity .or. n /= self%order) &
            call fail_input_io_mpi(0, -1, "Davidson product dimensions")
        compare = self%checks .and. self%checked_iterations < 100 .and. purpose /= check_cache
        header = [purpose,self%sequence+1,self%block,n,width,merge(1,0,compare),0,0]
        call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, status)
        call check_mpi(status, "Davidson dispatch")
        self%input(:,:width) = vectors
        if (compare) self%reference(:,:width) = vectors
        call execute_batch(self, multiply, purpose, width, images, compare)
    end subroutine

    subroutine broadcast_input(self, width)
        class(mpi_davidson_session), intent(inout) :: self
        integer, intent(in) :: width
        call broadcast_values(self%input, int(self%order,int64)*width)
    end subroutine

    subroutine execute_batch(self, multiply, purpose, width, images, compare)
        class(mpi_davidson_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: purpose, width
        real(real64), intent(inout) :: images(self%order,width)
        logical, intent(in) :: compare
        real(real64) :: start

        self%sequence = self%sequence+1
        if (purpose == check_cache) self%diagnostic_products = self%diagnostic_products+width
        start = mpi_wtime()
        call self%broadcast_input(width)
        self%broadcast_seconds = self%broadcast_seconds + mpi_wtime()-start
        call self%input_storage%observe_prefix(8_int64*self%order*width)
        if (compare.and.mpi_rank==0) call self%reference_storage%observe_prefix(8_int64*self%order*width)
        if (compare) call compare_batch(self%order, width, self%input, self%reference, &
            trim(purpose_name(purpose)), self%sequence, self%rank_diff)
        start = mpi_wtime()
        ! Pass the full contiguous allocation. An explicit-shape callback reads the leading width columns.
        call multiply(self%order, width, self%input, images)
        self%operator_seconds = self%operator_seconds + mpi_wtime()-start
        ! A completed product leaves workers ready for another request. Return
        ! through the solver so the owner can deliver a paired failure message.
        if (mpi_rank == 0) then
            if (.not. all(ieee_is_finite(images))) self%product_status = -1002
        end if
    end subroutine

    subroutine inspect_basis(self, multiply, stage, iteration, n, columns, first, high_end, basis, products)
        class(mpi_davidson_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        character(*), intent(in) :: stage
        integer, intent(in) :: iteration, n, columns, first
        logical, intent(in) :: high_end
        real(real64), intent(in) :: basis(n,columns), products(n,columns)
        type(memory_object) :: difference_storage
        real(real64), allocatable :: difference(:,:)
        real(real64) :: orth_error, skew_error, cache_error
        integer :: column, position, status
        character(16) :: comparison

        self%checked_iterations = iteration
        call basis_errors(n, columns, first, basis, products, orth_error, skew_error)
        call difference_storage%request('davidson_difference',mpi_rank,self%block,8_int64*n*(columns-first+1))
        allocate(difference(n,columns-first+1), stat=status)
        call difference_storage%acquire(status,promised=8_int64*n*(columns-first+1))
        if (status /= 0) call fail_input_io_mpi(status, -1, "Davidson cache check")
        do column = first, columns
            position = column-first+1
            call self%apply(multiply, check_cache, n, 1, basis(:,column), difference(:,position))
            if (self%product_status /= 0) return
            if (high_end) difference(:,position) = -difference(:,position)
            difference(:,position) = products(:,column)-difference(:,position)
        end do
        call difference_storage%touch()
        cache_error = spectral_norm(difference)
        write(comparison,'(es16.7e3)') self%rank_diff
        if (stage == "after_restart") comparison = "NA"
        write(output_unit,'(a,a,3(a,i0),2a,3(a,es16.7e3))') "Davidson check ", stage, " iter=", iteration, &
            " subspace=", columns, " first_col=", first, " rank_diff=", trim(comparison), " orth_error=", orth_error, &
            " projection_skew=", skew_error, " cache_error=", cache_error
        flush(output_unit)
    end subroutine
end module mpi_davidson
