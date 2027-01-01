! A symmetry block owns one bounded numerical 9j table per row worker.
module jj2lsj_nine_j
    ! Module dependencies
    use iso_fortran_env, only: int64, real64
    use wigner_9j, only: wigner_9j_value
    implicit none (type, external)

    ! Module interface
    private
    public :: nine_j_table, prepare_nine_j, worker_table, evaluate_nine_j

    ! Module constants
    integer, parameter :: buckets = 1021, ways = 4
    ! Polynomial weights 29**(i-1) modulo buckets. Only the bucket depends on the hash.
    integer(int64), parameter :: weights(9) = [1,29,841,906,749,280,973,650,472]

    ! Derived types
    type :: entry
        ! Components
        integer :: key(9), status
        real(real64) :: value
    end type

    type :: nine_j_table
        private
        ! Components
        type(entry) :: slots(ways,buckets)
    end type
contains
    subroutine prepare_nine_j(tables, workers, budget)
        ! Arguments
        type(nine_j_table), allocatable, intent(out) :: tables(:)
        integer, intent(in) :: workers
        integer(int64), intent(in) :: budget

        ! Local declarations
        integer :: status, i

        if (workers <= 0 .or. budget <= 0) return
        if (budget/workers < storage_size(tables,kind=int64)/8) return
        allocate(tables(workers),stat=status)
        if (status /= 0) return
        do i = 1,workers
            tables(i)%slots%status = 0
        end do
    end subroutine prepare_nine_j

    ! Called once per row, outside the sum. Only the owning worker writes its slots.
    recursive function worker_table(tables) result(table)
        ! Module dependencies
        use ieee_arithmetic, only: ieee_round_type, ieee_nearest, ieee_support_rounding, ieee_get_rounding_mode, &
            ieee_support_underflow_control, ieee_get_underflow_mode, operator(==)
!$      use omp_lib, only: omp_get_thread_num

        ! Arguments and result
        type(nine_j_table), target, optional, intent(inout) :: tables(:)
        type(nine_j_table), pointer :: table

        ! Local declarations
        integer :: worker
        type(ieee_round_type) :: rounding
        logical :: gradual

        nullify(table)
        if (.not. present(tables)) return
        worker = 1
!$      worker = omp_get_thread_num()+1
        if (worker > size(tables)) return
        if (.not. ieee_support_rounding(ieee_nearest)) return
        if (.not. ieee_support_underflow_control(0.0_real64)) return
        call ieee_get_rounding_mode(rounding)
        call ieee_get_underflow_mode(gradual)
        if (rounding == ieee_nearest .and. gradual) then
            table => tables(worker)
        else
            tables(worker)%slots%status = 0
        end if
    end function worker_table

    ! Check-only calls stay with wigner_9j_value. Mode zero is implicit here.
    recursive subroutine evaluate_nine_j(key, status, value, table, hit)
        ! Arguments
        integer, intent(in) :: key(9)
        integer, intent(out) :: status
        real(real64), intent(inout) :: value
        type(nine_j_table), optional, intent(inout) :: table
        logical, optional, intent(out) :: hit

        ! Local declarations
        integer :: bucket, way

        if (present(hit)) hit = .false.
        way = ways+1
        if (present(table) .and. all(key /= 0)) then
            bucket = 1+int(modulo(sum(weights*key),int(buckets,int64)))
            do way = 1,ways
                associate (item => table%slots(way,bucket))
                    if (item%status == 0) exit
                    if (all(item%key == key)) then
                        if (present(hit)) hit = .true.
                        status = item%status
                        value = item%value
                        return
                    end if
                end associate
            end do
        end if

        ! A full bucket, zero reduction or unavailable table uses the original evaluation.
        call wigner_9j_value(key(1),key(2),key(3),key(4),key(5),key(6),key(7),key(8),key(9),0,status,value)
        if (way > ways .or. status /= 1) return
        call remember(table%slots(way,bucket),key,status,value)
    end subroutine evaluate_nine_j

    ! Keep IEEE environment handling off the hit and direct-evaluation paths.
    recursive subroutine remember(item, key, status, value)
        ! Module dependencies
        use ieee_arithmetic, only: ieee_is_finite

        ! Arguments
        type(entry), intent(inout) :: item
        integer, intent(in) :: key(9), status
        real(real64), intent(in) :: value

        if (ieee_is_finite(value)) item = entry(key,status,value)
    end subroutine remember
end module jj2lsj_nine_j
