module mpi_davidson_transport
    use iso_fortran_env, only: int64, real64
    use ieee_arithmetic, only: ieee_is_finite
    use davidson_callbacks, only: davidson_context, davidson_matrix_vector_operator
    use mpi_state, only: mpi_rank, mpi_comm, mpi_comm_world, mpi_bcast, mpi_integer
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_davidson_exchange, only: broadcast_values, check_mpi
    use solver_dimensions, only: davidson_workspace_size
    implicit none (type, external)
    private
    public :: product_session, batch_workspace, verify_roots, allocate_davidson_workspace

    type :: batch_workspace
        integer, allocatable :: selected(:), scratch(:)
        real(real64), allocatable :: images(:,:)
    end type

    integer, parameter :: finished=0, initialize=2, verify_roots=4

    type, extends(davidson_context) :: product_session
        type(mpi_comm) :: communicator
        integer :: block, order, capacity, sequence=0
        real(real64), allocatable :: input(:,:)
    contains
        procedure :: open => open_session, prepare, complete, serve
        procedure :: apply => request_product
        procedure :: verify_root
        procedure :: broadcast_input
    end type
contains
    ! The serial reverse-communication offsets and BLAS lengths are default integers.
    ! Reject unaddressable workspaces before forming any of those offsets.
    subroutine allocate_davidson_workspace(n, roots, limit, workspace)
        integer, intent(in) :: n, roots, limit
        real(real64), allocatable, intent(out) :: workspace(:)
        integer :: count, status

        ! Every rank validates the coordinator before workers allocate the shorter result buffer.
        count = davidson_workspace_size(n,roots,limit)
        if (count == 0) call fail_input_io_mpi(0, -1, "Davidson workspace offsets")
        if (mpi_rank /= 0) count = davidson_workspace_size(n,roots,0)
        allocate(workspace(count), stat=status)
        if (status /= 0) call fail_input_io_mpi(status, -1, "Davidson workspace allocation")
    end subroutine

    subroutine open_session(self,block,order,capacity)
        class(product_session), intent(inout) :: self
        integer, intent(in) :: block,order,capacity

        self%communicator = mpi_comm_world
        self%block = block
        self%order = order
        self%capacity = capacity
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
        end if
    end subroutine verify_root

    subroutine prepare(self,batch,limit,roots,status)
        class(product_session), intent(inout) :: self
        type(batch_workspace), intent(out) :: batch
        integer, intent(in) :: limit,roots
        integer, intent(out) :: status

        allocate(self%input(self%order,self%capacity), batch%images(self%order,self%capacity), stat=status)
        if (mpi_rank == 0 .and. status == 0) then
            allocate(batch%selected(limit), batch%scratch(6*limit+roots), stat=status)
        end if
    end subroutine

    subroutine complete(self,status,iterations,products)
        class(product_session), intent(in) :: self
        integer, intent(in) :: status,iterations,products
        integer :: header(7),mpi_status

        header = [finished,self%sequence+1,self%block,self%order,status,iterations,products]
        call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, mpi_status)
        call check_mpi(mpi_status, "Davidson completion")
    end subroutine

    subroutine serve(self,multiply,images,header)
        class(product_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        real(real64), intent(inout) :: images(self%order,self%capacity)
        integer, intent(out) :: header(7)
        integer :: mpi_status

        do
            call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, mpi_status)
            call check_mpi(mpi_status, "Davidson request")
            if (any(header(2:4) /= [self%sequence+1,self%block,self%order])) &
                call fail_input_io_mpi(0, -1, "Davidson request sequence")
            if (header(1) == finished) exit
            if (header(1) < initialize .or. header(1) > verify_roots .or. header(5) < 1 .or. &
                header(5) > self%capacity) call fail_input_io_mpi(0, -1, "Davidson request dimensions")
            call execute_batch(self, multiply, header(5), images)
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

        if (width < 1 .or. width > self%capacity .or. n /= self%order) &
            call fail_input_io_mpi(0, -1, "Davidson product dimensions")
        header = [purpose,self%sequence+1,self%block,n,width,0,0]
        call mpi_bcast(header, size(header), mpi_integer, 0, self%communicator, status)
        call check_mpi(status, "Davidson dispatch")
        self%input(:,:width) = vectors
        call execute_batch(self, multiply, width, images)
    end subroutine

    subroutine broadcast_input(self, width)
        class(product_session), intent(inout) :: self
        integer, intent(in) :: width
        call broadcast_values(self%input, int(self%order,int64)*width)
    end subroutine

    subroutine execute_batch(self, multiply, width, images)
        class(product_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: width
        real(real64), intent(inout) :: images(self%order,width)

        self%sequence = self%sequence+1
        call self%broadcast_input(width)
        ! Pass the full contiguous allocation. An explicit-shape callback reads the leading width columns.
        call multiply(self%order, width, self%input, images)
        ! A completed product leaves workers ready for another request. Return
        ! through the solver so the owner can deliver a paired failure message.
        if (mpi_rank == 0) then
            if (.not. all(ieee_is_finite(images))) self%product_status = -1002
        end if
    end subroutine
end module mpi_davidson_transport
