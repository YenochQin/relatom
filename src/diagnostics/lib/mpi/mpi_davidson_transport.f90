module mpi_davidson_transport
    use iso_fortran_env, only: int64, real64
    use ieee_arithmetic, only: ieee_is_finite
    use davidson_callbacks, only: davidson_context, davidson_matrix_vector_operator
    use mpi_state, only: mpi_rank, mpi_comm, mpi_comm_world, mpi_bcast, mpi_integer
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_davidson_exchange, only: broadcast_values, check_mpi
    use solver_dimensions, only: davidson_workspace_size
    use iso_fortran_env, only: output_unit
    use memory_ledger, only: memory_object
    use mpi_state, only: mpi_wtime
    use mpi_davidson_checks, only: diagnostics_enabled, compare_batch, basis_errors, spectral_norm
    implicit none (type, external)
    private
    public :: product_session, batch_workspace, verify_roots, allocate_davidson_workspace

    type :: batch_workspace
        integer, allocatable :: selected(:), scratch(:)
        real(real64), allocatable :: images(:,:)
        type(memory_object) :: image_storage,integer_storage
    end type

    integer, parameter :: finished=0, initialize=2, check_cache=4, verify_roots=5
    character(10), parameter :: purpose_name(2:5) = [character(10) :: "initial", "expand", "cache", "verify"]

    type, extends(davidson_context) :: product_session
        type(memory_object) :: input_storage,reference_storage
        type(mpi_comm) :: communicator
        integer :: block, order, capacity, sequence=0, diagnostic_products=0
        integer :: checked_iterations=0, verification_products=0
        real(real64) :: rank_diff=0, broadcast_seconds=0, operator_seconds=0, wait_seconds=0
        real(real64), allocatable :: input(:,:), reference(:,:)
    contains
        procedure :: open => open_session, prepare, complete, serve
        procedure :: apply => request_product
        procedure :: verify_root
        procedure :: inspect => inspect_basis
        procedure :: broadcast_input
    end type
contains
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

    subroutine open_session(self,block,order,capacity)
        class(product_session), intent(inout) :: self
        integer, intent(in) :: block,order,capacity

        self%communicator = mpi_comm_world
        self%block = block
        self%order = order
        self%capacity = capacity
        self%checks = diagnostics_enabled()
        self%report = self%report.or.self%checks
    end subroutine

    subroutine verify_root(self,root,residual,tolerance,status)
        use iso_fortran_env, only: error_unit
        use davidson_eigensolver, only: valid_root_residual
        class(product_session), intent(in) :: self
        integer, intent(in) :: root
        real(real64), intent(in) :: residual, tolerance
        integer, intent(inout) :: status

        if (.not.valid_root_residual(residual,tolerance)) then
            status = -1004
            write(error_unit,'(a,i0,a,i0,2(a,es23.14e3))') "Davidson verification failed block=", self%block, &
                " root=",root," residual=",residual," tol=",tolerance
        else if (self%report.or.self%checks) then
            write(output_unit,'(a,i0,a,i0,2(a,es23.14e3))') "Davidson verified block=", self%block, &
                " root=",root," residual=",residual," tol=",tolerance
        end if
    end subroutine verify_root

    subroutine prepare(self,batch,limit,roots,status)
        class(product_session), intent(inout) :: self
        type(batch_workspace), intent(out) :: batch
        integer, intent(in) :: limit,roots
        integer, intent(out) :: status
        integer(int64) :: batch_bytes

        batch_bytes=8_int64*self%order*self%capacity
        call self%input_storage%request('davidson_input',mpi_rank,self%block,batch_bytes)
        call batch%image_storage%request('davidson_images',mpi_rank,self%block,batch_bytes)
        allocate(self%input(self%order,self%capacity), batch%images(self%order,self%capacity), stat=status)
        call self%input_storage%acquire(status)
        call batch%image_storage%acquire(status)
        if (self%checks .and. status == 0) then
            call self%reference_storage%request('davidson_reference',mpi_rank,self%block,batch_bytes)
            allocate(self%reference(self%order,self%capacity), stat=status)
            call self%reference_storage%acquire(status)
        end if
        if (mpi_rank == 0 .and. status == 0) then
            call batch%integer_storage%request('solver_integers',mpi_rank,self%block,4_int64*(7_int64*limit+roots))
            allocate(batch%selected(limit), batch%scratch(6*limit+roots), stat=status)
            call batch%integer_storage%acquire(status)
        end if
    end subroutine

    subroutine complete(self,status,iterations,products)
        class(product_session), intent(in) :: self
        integer, intent(in) :: status,iterations,products
        integer :: header(7),mpi_status

        header = [finished,self%sequence+1,self%block,self%order,status,iterations,products]
        call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, mpi_status)
        call check_mpi(mpi_status, "Davidson completion")
        if (self%checks) write(output_unit,'(a,i0,3(a,i0),2(a,es12.4))') "Davidson totals block=", self%block, &
            " products=", products, " diagnostic_products=", self%diagnostic_products, &
            " verification_products=", self%verification_products, " broadcast_s=", self%broadcast_seconds, &
            " operator_s=", self%operator_seconds
    end subroutine

    subroutine serve(self,multiply,images,header)
        class(product_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        real(real64), intent(inout) :: images(self%order,self%capacity)
        integer, intent(out) :: header(7)
        integer :: mpi_status
        real(real64) :: start

        do
            start = mpi_wtime()
            call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, mpi_status)
            call check_mpi(mpi_status, "Davidson request")
            self%wait_seconds = self%wait_seconds + mpi_wtime()-start
            if (any(header(2:4) /= [self%sequence+1,self%block,self%order])) &
                call fail_input_io_mpi(0, -1, "Davidson request sequence")
            if (header(1) == finished) exit
            if (header(1) < initialize .or. header(1) > verify_roots .or. header(5) < 1 .or. &
                header(5) > self%capacity) call fail_input_io_mpi(0, -1, "Davidson request dimensions")
            call execute_batch(self, multiply, header(1), header(5), images, header(6) == 1)
        end do
    end subroutine

    ! Only rank zero enters this callback. No local address or workspace offset is transmitted.
    subroutine request_product(self, multiply, purpose, n, width, vectors, images)
        class(product_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: purpose, n, width
        real(real64), intent(in) :: vectors(n,width)
        real(real64), intent(inout) :: images(n,width)
        integer :: header(7), status
        logical :: compare

        if (width < 1 .or. width > self%capacity .or. n /= self%order) &
            call fail_input_io_mpi(0, -1, "Davidson product dimensions")
        compare = self%checks .and. self%checked_iterations < 100 .and. purpose /= check_cache
        header = [purpose,self%sequence+1,self%block,n,width,merge(1,0,compare),0]
        call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, status)
        call check_mpi(status, "Davidson dispatch")
        self%input(:,:width) = vectors
        if (compare) self%reference(:,:width) = vectors
        call execute_batch(self, multiply, purpose, width, images, compare)
    end subroutine

    subroutine broadcast_input(self, width)
        class(product_session), intent(inout) :: self
        integer, intent(in) :: width
        call broadcast_values(self%input, int(self%order,int64)*width)
    end subroutine

    subroutine execute_batch(self, multiply, purpose, width, images, compare)
        class(product_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: purpose, width
        real(real64), intent(inout) :: images(self%order,width)
        logical, intent(in) :: compare
        real(real64) :: start

        self%sequence = self%sequence+1
        if (purpose == verify_roots) self%verification_products = self%verification_products+width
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
        class(product_session), intent(inout) :: self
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
end module mpi_davidson_transport
