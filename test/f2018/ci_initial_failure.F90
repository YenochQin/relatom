! Link a DSPEVX double only into this executable. Even a plausible vector
! must not reach Davidson if the initial solve reports failure or too few roots.
program ci_initial_failure
    use, intrinsic :: iso_fortran_env, only: real64
    use initialize_dense_eigenvectors_interface, only: initialize_dense_eigenvectors
    use initialize_sparse_eigenvectors_interface, only: initialize_sparse_eigenvectors
    use rci_restart_records, only: write_matrix_header, write_matrix_row
    use ci_restart_units, only: restart_matrix_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
#ifdef CHECK_MPI
    use mpi_state, only: mpi_init, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_rank, mpi_process_count, mpi_finalize
#endif
    implicit none (type, external)
    integer, parameter :: n = 8, leading = 3, roots = 2
    integer :: column, offset
    real(real64) :: basis((n+1)*roots), packed(leading*(leading+1)/2)
    real(real64), allocatable :: diagonal(:)
    character(8) :: storage, fault
#ifdef CHECK_MPI
    integer :: status
    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
#else
    integer, parameter :: mpi_rank=0, mpi_process_count=1
#endif

    call get_command_argument(1,storage)
    call get_command_argument(2,fault)
    basis = -99
    if (storage == "disk") then
        open(newunit=restart_matrix_unit,status="scratch",access="stream",form="unformatted")
        call write_matrix_header(restart_matrix_unit,n,n,mpi_rank,mpi_process_count)
        do column = mpi_rank+1,n,mpi_process_count
            ! Damage the last row only, outside the leading submatrix (worker 1 with two ranks).
            if (column == n) then
                if (fault == "badrow") then
                    write(restart_matrix_unit) 24,1,0.0_real64,real(column,real64),column-1,24
                    cycle
                else if (fault == "badvalue") then
                    write(restart_matrix_unit) 24,1,0.0_real64,ieee_value(0.0_real64,ieee_quiet_nan),column,24
                    cycle
                else if (fault == "badshift") then
                    write(restart_matrix_unit) 24,1,ieee_value(0.0_real64,ieee_quiet_nan),real(column,real64),column,24
                    cycle
                else if (fault == "repeat") then
                    write(restart_matrix_unit) 48,3,0.0_real64,[1.0_real64,2.0_real64,3.0_real64],1,1,column,48
                    cycle
                else if (fault == "count") then
                    write(restart_matrix_unit) 108,huge(0),0.0_real64,[(1.0_real64,offset=1,n)],[(offset,offset=1,n)],108
                    cycle
                else if (fault == "marker") then
                    write(restart_matrix_unit) 24,1,0.0_real64,real(column,real64),column,23
                    cycle
                else if (fault == "trunc") then
                    write(restart_matrix_unit) 24,1,0.0_real64,real(column,real64),column
                    cycle
                end if
            end if
            call write_matrix_row(restart_matrix_unit,1,column,1,0.0_real64,[real(column,real64)],[column])
        end do
#ifdef CHECK_MPI
        call initialize_sparse_eigenvectors(leading,n,roots,basis,0.0_real64,1,diagonal)
#else
        rewind(restart_matrix_unit)
        allocate(diagonal(n))
        call initialize_sparse_eigenvectors(leading,n,0,1,roots,basis,restart_matrix_unit,0.0_real64,diagonal)
#endif
        close(restart_matrix_unit)
    else
        packed = 0
        offset = 0
        do column = mpi_rank+1,leading,mpi_process_count
            offset = offset+column
            packed(offset) = real(column,real64)
        end do
#ifdef CHECK_MPI
        call initialize_dense_eigenvectors(leading,n,roots,basis,packed,1)
#else
        call initialize_dense_eigenvectors(leading,n,roots,basis,packed)
#endif
    end if
    if (mpi_rank == 0) then
        if (any(basis(n*roots+1:) /= [1,2])) error stop "wrong initial energies"
        print *, "initial basis returned"
    end if
#ifdef CHECK_MPI
    call mpi_finalize(status)
#endif
end program

subroutine dspevx(jobz,range,uplo,n,ap,vl,vu,il,iu,abstol,m,w,z,ldz,work,iwork,ifail,info)
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none (type, external)
    character(1), intent(in) :: jobz,range,uplo
    integer, intent(in) :: n,il,iu,ldz
    real(real64), intent(in) :: vl,vu,abstol
    real(real64), intent(inout) :: ap(*)
    integer, intent(out) :: m,info,iwork(*),ifail(*)
    real(real64), intent(out) :: w(*),z(ldz,*),work(*)
    character(8) :: fault

    if (n /= 3 .or. il /= 1 .or. iu /= 2) error stop "unexpected initial interval"
    if (any(ap(:6) /= [1,0,2,0,0,3])) error stop "unexpected initial matrix"
    if (jobz /= "V" .or. range /= "I" .or. uplo /= "U") error stop "unexpected initial DSPEVX options"
    call get_command_argument(2,fault)
    work(1) = abstol
    iwork(1) = 0
    ifail(:n) = 0
    m = 2
    info = 0
    w(:2) = [1,2]
    z(:,:2) = 0
    z(1,1) = 1
    z(2,2) = 1
    if (fault == "failed") then
        info = 1
        ifail(1) = 1
    end if
    if (fault == "short") m = 1
    if (fault == "nan") z(1,1) = ieee_value(0.0_real64,ieee_quiet_nan)
end subroutine
