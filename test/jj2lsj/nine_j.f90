! Compare jj2lsj's numerical cache with the original ordered 9j evaluation.
program test_nine_j
    use iso_fortran_env, only: real64, int64
    use ieee_arithmetic, only: ieee_round_type, ieee_get_rounding_mode, ieee_set_rounding_mode, &
        ieee_down, ieee_nearest, ieee_support_rounding, ieee_support_underflow_control, ieee_set_underflow_mode
    use jj2lsj_nine_j, only: nine_j_table, prepare_nine_j, worker_table, evaluate_nine_j
    use wigner_9j, only: wigner_9j_value
    use log_factorial_table, only: initialize_log_factorial_table
    use physical_constants, only: initialize_physical_constants
    implicit none (type, external)

    ! Five distinct allowed keys from the 4f6 5d2 fixture hash to the same bucket.
    integer, parameter :: collisions(9,5) = reshape([ &
        6,4,6,6,2,6,10,2,8, 6,6,12,6,2,8,12,6,8, 8,4,6,6,2,4,10,6,8, &
        10,4,6,2,2,4,8,2,8, 12,2,14,6,2,6,6,4,8],[9,5])
    integer, parameter :: cancel(9) = [2,2,2,2,2,2,2,2,2]
    integer, parameter :: reduced(9) = [0,2,2,2,2,2,2,2,2]
    type(nine_j_table), allocatable, target :: tables(:)
    type(nine_j_table), pointer :: cache
    type(ieee_round_type) :: saved
    integer(int64) :: bytes
    integer :: status, i
    real(real64) :: value

    call initialize_physical_constants
    call initialize_log_factorial_table
    bytes = storage_size(tables,kind=int64)/8
    call prepare_nine_j(tables,4,4*bytes-1)
    if (allocated(tables)) error stop "Ignored worker budget"
    call prepare_nine_j(tables,4,4*bytes)
    if (.not.allocated(tables)) error stop "Missing worker tables"

    ! The check-only API preserves its inout argument even on rejection.
    value = -0.0_real64
    call wigner_9j_value(2,2,8,2,2,2,2,2,2,1,status,value)
    if (status /= 0 .or. transfer(value,0_int64) /= transfer(-0.0_real64,0_int64)) error stop "Check-only rejection"
    if (.not.ieee_support_underflow_control(value) .or. .not.ieee_support_rounding(ieee_nearest)) then
        cache => worker_table(tables)
        if (associated(cache)) error stop "Unverified floating-point mode"
        call compare(cancel,cache,.false.)
        print '(a)', "Direct 9j fallback on a platform without IEEE mode control"
        stop
    end if
!$omp parallel default(none) shared(tables) private(cache,i) num_threads(4)
    cache => worker_table(tables)
    if (.not.associated(cache)) error stop "Missing thread table"
    do i = 1,5
        call compare(collisions(:,i),cache,.false.)
        call compare(collisions(:,i),cache,i<=4)
    end do
    call compare(collisions(:,1),cache,.true.)
    call compare(reduced,cache,.false.)
    call compare(reduced,cache,.false.)
    call compare(cancel,cache,.false.)
    call compare(cancel,cache,.true.)
    call compare([2,2,2,6,2,6,4,4,8],cache,.false.)
    call compare([6,2,6,2,2,2,4,4,8],cache,.false.)
!$omp end parallel

    if (ieee_support_rounding(ieee_down)) then
        call ieee_get_rounding_mode(saved)
        call ieee_set_rounding_mode(ieee_down)
        cache => worker_table(tables)
        if (associated(cache)) error stop "Cache enabled under directed rounding"
        call compare(cancel,cache,.false.)
        call ieee_set_rounding_mode(saved)
        cache => worker_table(tables)
        call compare(cancel,cache,.false.)
        call compare(cancel,cache,.true.)
    end if
    call ieee_set_underflow_mode(.false.)
    cache => worker_table(tables)
    call ieee_set_underflow_mode(.true.)
    if (associated(cache)) error stop "Cache enabled without gradual underflow"
    cache => worker_table(tables)
    call compare(cancel,cache,.false.)
    call compare(cancel,cache,.true.)
    call prepare_nine_j(tables,1,bytes)
    cache => worker_table(tables)
    call compare(cancel,cache,.false.)
    print '(a,i0)', "9j bytes per worker ", bytes
contains
    recursive subroutine compare(key, table, expected_hit)
        ! Arguments
        integer, intent(in) :: key(9)
        type(nine_j_table), optional, intent(inout) :: table
        logical, intent(in) :: expected_hit

        ! Local declarations
        integer :: direct_status, cached_status
        real(real64) :: direct, cached
        logical :: hit

        call wigner_9j_value(key(1),key(2),key(3),key(4),key(5),key(6),key(7),key(8),key(9),1,direct_status,direct)
        if (direct_status /= 1) error stop "Invalid test key"
        call wigner_9j_value(key(1),key(2),key(3),key(4),key(5),key(6),key(7),key(8),key(9),0,direct_status,direct)
        call evaluate_nine_j(key,cached_status,cached,table,hit)
        if (hit .neqv. expected_hit) error stop "Wrong 9j cache path"
        if (direct_status /= cached_status) error stop "Changed 9j evaluation status"
        if (transfer(direct,0_int64) /= transfer(cached,0_int64)) error stop "Changed 9j bits"
    end subroutine compare
end program test_nine_j
