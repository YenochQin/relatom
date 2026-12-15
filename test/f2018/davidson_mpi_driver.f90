! Inject faults at the transport boundary. Neither the production operator
! nor the serial eigensolver knows which (if any) fault is active.
module davidson_transport_probe
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_davidson, only: mpi_davidson_session
    use mpi_davidson_checks, only: broadcast_values
    use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix
    use mpi_io_errors, only: fail_input_io_mpi
    implicit none (type, external)

    type, extends(mpi_davidson_session) :: probe_session
        integer(int64) :: sequence_bits=0
        integer :: previous_diagnostics=0
    contains
        procedure :: broadcast_input => inject
    end type
    character(20) :: scenario
    integer :: calls
contains
    subroutine inject(self, width)
        class(probe_session), intent(inout) :: self
        integer, intent(in) :: width
        integer :: column, row
        if (self%sequence == 1) then
            call broadcast_values(self%input, int(self%order,int64))
            if (mpi_rank == 1) call perturb(self%input(:,1))
        end if
        call self%mpi_davidson_session%broadcast_input(width)
        if (self%sequence == 1 .and. mpi_rank == 1 .and. scenario == "after") call perturb(self%input(:,1))
        ! Fingerprint every non-diagnostic batch, including the final verification.
        if (self%diagnostic_products == self%previous_diagnostics) then
            self%sequence_bits = ieor(ishftc(self%sequence_bits,1),int(width,int64))
            do column = 1,width
                do row = 1,self%order
                    self%sequence_bits = ieor(ishftc(self%sequence_bits,1),transfer(self%input(row,column),0_int64))
                end do
            end do
        end if
        self%previous_diagnostics = self%diagnostic_products
    end subroutine

    subroutine perturb(vector)
        real(real64), intent(inout) :: vector(:)
        integer :: k, peak
        peak = maxloc(abs(vector),dim=1)
        do k = 1,3
            vector(peak) = nearest(vector(peak),1.0_real64)
        end do
    end subroutine

    subroutine observed_product(n, width, vectors, images)
        integer, intent(in) :: n, width
        real(real64), intent(in) :: vectors(n,width)
        real(real64), intent(inout) :: images(n,width)
        real(real64), allocatable :: reference(:,:)
        integer :: j, i
        allocate(reference(n,width))
        if (mpi_rank == 0) reference = vectors
        call broadcast_values(reference, int(n,int64)*width)
        do j = 1,width
            do i = 1,n
                if (transfer(reference(i,j),0_int64) /= transfer(vectors(i,j),0_int64)) &
                    call fail_input_io_mpi(0,-1,"operator saw mismatched trial vector")
            end do
        end do
        calls = calls+1
        if (scenario == "worker" .and. mpi_rank == 1) call fail_input_io_mpi(0,-1,"injected worker failure")
        call multiply_mpi_sparse_matrix(n,width,vectors,images)
        if (scenario == "badproduct" .and. calls == 1) images(1,1) = ieee_value(0.0_real64,ieee_quiet_nan)
        if (scenario == "cache" .and. calls == 1) images(1,1) = images(1,1)+1
    end subroutine
end module

program davidson_mpi_driver
    use davidson_transport_probe
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_size, mpi_comm_world
    use mpi_davidson, only: allocate_davidson_workspace
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets
    implicit none (type, external)
    integer :: status, iterations, products, run, position, j, n, roots, limit, budget, width, chain, local_size, run_index
    real(real64), allocatable :: workspace(:), diagonal(:), matrix(:,:), reference(:,:), actual(:,:), energies(:)
    real(real64) :: angle, residual, gram_error, projector_error, tolerance
    type(probe_session) :: session
    logical :: cluster, upper

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    call get_command_argument(1,scenario)
    cluster = scenario == "cluster"
    upper = scenario == "upper"
    n = merge(14,140,cluster)
    roots = merge(2,5,cluster)
    chain = merge(7,n,cluster)
    limit = merge(8,70,cluster)
    budget = merge(101,500,scenario == "limit")
    width = merge(2,1,cluster)
    tolerance = merge(0.0_real64,1.e-12_real64,scenario == "limit")
    allocate(hamiltonian_values(2*n),matrix_partner_indices(2*n),stored_segment_end_offsets(0:n))
    allocate(diagonal(n), matrix(n,n), reference(n,roots), actual(n,roots), energies(roots))
    matrix = 0
    position = 0
    stored_segment_end_offsets = 0
    do j = 1,n
        diagonal(j) = 2.0_real64 + ((j-1)/chain)*1.0e-7_real64
        matrix(j,j) = diagonal(j)
        if (mod(j-1,chain) /= 0) then
            matrix(j,j-1) = -1
            matrix(j-1,j) = -1
        end if
        if (mod(j-1,mpi_process_count) /= mpi_rank) cycle
        if (mod(j-1,chain) /= 0) call add_entry(j-1,-1.0_real64)
        call add_entry(j,diagonal(j))
        stored_segment_end_offsets(j) = position
    end do
    call allocate_davidson_workspace(n,roots,limit,workspace)
    workspace = 0
    do j = 1,roots
        workspace((j-1)*n+merge(1+(j-1)*chain,j,cluster)) = 1
    end do
    local_size = size(workspace)
    if (scenario == "short" .and. mpi_rank == 1) local_size = 1
    if (scenario == "missing") workspace(:n) = 0
    if (scenario == "nan") workspace(1) = ieee_value(0.0_real64,ieee_quiet_nan)
    do run = 1,2
        calls = 0
        call session%solve(observed_product, run, 2, diagonal, roots, limit, width, budget, workspace(:local_size), &
            iterations, products, status, .false., upper, tolerance)
        if (scenario == "badproduct") then
            if (status /= -1002 .or. calls /= 1) error stop "nonfinite operator result"
            exit
        end if
        if (scenario == "limit" .or. scenario == "cache") then
            if (status == 0) error stop "accepted damaged or incomplete solve"
            if (scenario == "limit" .and. (status /= 2048 .or. iterations /= 101)) error stop "limit status"
            exit
        end if
        if (scenario == "missing" .or. scenario == "nan" .or. scenario == "short") then
            if (calls /= 0 .or. status /= merge(512,8192,scenario=="short")) error stop "preflight"
            exit
        end if
        if (status /= 0 .or. calls /= session%sequence) error stop "MPI solve status or request pairing"
        if (mpi_rank == 0) write(*,'(a,*(1x,z16.16))') "formal bits",session%sequence_bits, &
            transfer(workspace(:(n+1)*roots),[0_int64])
        if (cluster .and. run == 1 .and. products <= limit) error stop "missing cluster restart"
        actual = reshape(workspace(:n*roots),shape(actual))
        energies = workspace(n*roots+1:(n+1)*roots)
        reference = 0
        residual = 0
        do j = 1,roots
            angle = acos(-1.0_real64)*merge(1,merge(n-j+1,j,upper),cluster)/(chain+1)
            position = merge((j-1)*chain,0,cluster)
            reference(position+1:position+chain,j) = sqrt(2.0_real64/(chain+1))*sin([(run_index,run_index=1,chain)]*angle)
            if (abs(energies(j)-diagonal(position+1)+2*cos(angle)) > 1.e-10_real64) error stop "root order"
            residual = max(residual,norm2(matmul(matrix,actual(:,j))-energies(j)*actual(:,j)))
        end do
        gram_error = maxval(abs(matmul(transpose(actual),actual)-matmul(transpose(reference),reference)))
        projector_error = maxval(abs(matmul(actual,transpose(actual))-matmul(reference,transpose(reference))))
        if (.not. (max(residual,gram_error,projector_error) < 1.e-10_real64)) error stop "independent eigenpair check"
        if (mpi_rank == 0) write(*,'(a,3i6,3es16.7)') "independent",run,iterations,products,residual,gram_error,projector_error
    end do
    if (mpi_rank == 0) write(*,'(a,1x,a,3i7)') "PASS MPI driver",trim(scenario),status,iterations,products
    call mpi_finalize(status)
contains
    subroutine add_entry(row, value)
        integer, intent(in) :: row
        real(real64), intent(in) :: value
        position = position+1
        hamiltonian_values(position) = value
        matrix_partner_indices(position) = row
    end subroutine
end program
