! Optional plan 0020 replay. Set RELATOM_DAVIDSON_CHECKS=1 for trace output.
module replay_transport
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: iso_c_binding, only: c_intptr_t, c_loc
    use mpi_state, only: mpi_rank
    use mpi_davidson, only: mpi_davidson_session
    use mpi_davidson_checks, only: broadcast_values
    use davidson_callbacks, only: davidson_matrix_vector_operator
    use blas_lapack_interfaces, only: ddot
    implicit none (type, external)
    type, extends(mpi_davidson_session) :: replay_session
    contains
        procedure :: broadcast_input => replay_broadcast
        procedure :: inspect => trace_basis
    end type
    logical :: inject
contains
    integer function alignment(value)
        real(real64), target, intent(in) :: value
        alignment = int(modulo(transfer(c_loc(value),0_c_intptr_t),64_c_intptr_t))
    end function

    integer function first_element(value, desired)
        real(real64), target, intent(in) :: value
        integer, intent(in) :: desired
        first_element = 1
        if (desired >= 0) first_element = 1+modulo(desired-alignment(value),64)/8
    end function

    subroutine replay_broadcast(self, width)
        class(replay_session), intent(inout) :: self
        integer, intent(in) :: width
        integer :: peak, step
        real(real64) :: original
        if (inject .and. self%sequence == 1) then
            call broadcast_values(self%input,int(self%order,int64))
            if (mpi_rank == 1) then
                peak = maxloc(abs(self%input(:,1)),dim=1)
                original = self%input(peak,1)
                do step = 1,3
                    self%input(peak,1) = nearest(self%input(peak,1),1.0_real64)
                end do
                write(*,'(a,i0,a,es23.14e3)') "Injected row=", peak, " delta=", self%input(peak,1)-original
            end if
        end if
        call self%mpi_davidson_session%broadcast_input(width)
    end subroutine

    subroutine trace_basis(self, multiply, stage, iteration, n, columns, first, high_end, basis, products)
        class(replay_session), intent(inout) :: self
        procedure(davidson_matrix_vector_operator) :: multiply
        character(*), intent(in) :: stage
        integer, intent(in) :: iteration, n, columns, first
        logical, intent(in) :: high_end
        real(real64), intent(in) :: basis(n,columns), products(n,columns)
        integer :: j, i
        integer(int64) :: b_bits, w_bits
        do j = first,columns
            b_bits = 0
            w_bits = 0
            do i = 1,n
                b_bits = ieor(ishftc(b_bits,1),transfer(basis(i,j),0_int64))
                w_bits = ieor(ishftc(w_bits,1),transfer(products(i,j),0_int64))
            end do
            write(*,'(a,2i5,2(1x,z16.16))') "B W",iteration,j,b_bits,w_bits
            write(*,'(a,2i5,*(1x,z16.16))') "Upper",iteration,j, &
                (transfer(ddot(n,basis(:,i),1,products(:,j),1),0_int64),i=1,j)
        end do
        call self%mpi_davidson_session%inspect(multiply,stage,iteration,n,columns,first,high_end,basis,products)
    end subroutine
end module

program davidson_mpi_replay
    use replay_transport
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_process_count, mpi_wtime
    use mpi_initial_eigenvectors, only: assemble_sparse_submatrix, solve_mpi_packed
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets
    use blas_lapack_interfaces, only: dlamch
    implicit none (type, external)
    integer, parameter :: n=449037, head=2000, roots=5, limit=70
    real(real64), allocatable, target :: pool(:), packed_pool(:)
    real(real64), allocatable :: diagonal(:), leading(:), original_diagonal(:)
    real(real64), pointer, contiguous :: workspace(:), packed(:)
    integer :: status, j, position, first, length, scenario, packed_shift, workspace_shift, iterations, products, budget
    type(replay_session) :: session
    character(40) :: options
    real(real64) :: start

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    if (mpi_process_count /= 2 .or. command_argument_count() < 1) error stop "use two ranks and packed,workspace,budget"
    allocate(diagonal(n),stored_segment_end_offsets(0:n),hamiltonian_values(3*n),matrix_partner_indices(3*n))
    stored_segment_end_offsets = 0
    position = 0
    do j = 1,n
        diagonal(j) = -18.0_real64+real(modulo(47*j,257),real64)/64
        if (j <= roots) diagonal(j) = -20.75_real64+real(j,real64)/64
        if (modulo(j-1,2) /= mpi_rank) cycle
        if (j > head) then
            call entry(1+modulo(j,roots),real(modulo(37*j,257)-128,real64)/32768)
            call entry(6+modulo(89*j,head-5),real(modulo(71*j,263)-131,real64)/16384)
        else
            if (j > 41) call entry(j-41,real(modulo(j,31)-15,real64)/512)
            if (j > 7) call entry(j-7,real(modulo(17*j,29)-14,real64)/256)
        end if
        if (j > 1) call entry(j-1,-0.125_real64)
        call entry(j,diagonal(j))
        stored_segment_end_offsets(j) = position
    end do
    call assemble_sparse_submatrix(head,hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices,leading)
    length = merge((2*n+2*limit+11)*limit+roots,(n+1)*roots,mpi_rank==0)
    allocate(pool(length+8),packed_pool(size(leading)+8))
    original_diagonal = diagonal
    do scenario = 1,command_argument_count()
        diagonal = original_diagonal
        call get_command_argument(scenario,options)
        read(options,*) packed_shift, workspace_shift, budget
        inject = packed_shift == -2
        if (inject) packed_shift = 0
        first = first_element(pool(1),workspace_shift)
        workspace => pool(first:first+length-1)
        first = first_element(packed_pool(1),packed_shift)
        packed => packed_pool(first:first+size(leading)-1)
        packed = leading
        if (mpi_rank == 0) write(*,'(a,a,2i4)') "CASE ",trim(options),alignment(packed(1)),alignment(workspace(1))
        call solve_mpi_packed(packed,head,n,1,roots,2*dlamch("S"),workspace,1)
        start = mpi_wtime()
        call session%solve(multiply_mpi_sparse_matrix,1,2,diagonal,roots,limit,1,budget,workspace, &
            iterations,products,status,report=.true.)
        write(*,'(a,1x,a,4i7,4es14.5)') "DONE",trim(options),mpi_rank,iterations,products,status,mpi_wtime()-start, &
            session%broadcast_seconds, session%operator_seconds, session%wait_seconds
        if (mpi_rank == 0 .and. status == 0) write(*,'(a,*(1x,z16.16))') "Eigenvalue bits", &
            transfer(workspace(n*roots+1:(n+1)*roots),[0_int64])
        if (status /= 0 .and. (status /= 2048 .or. iterations /= budget)) error stop "unexpected replay result"
    end do
    call mpi_finalize(status)
contains
    subroutine entry(row,value)
        integer, intent(in) :: row
        real(real64), intent(in) :: value
        position = position+1
        hamiltonian_values(position) = value
        matrix_partner_indices(position) = row
    end subroutine
end program
