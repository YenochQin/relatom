! The reply carries the allocation, deficit, shared headroom and decision.
module mpi_grant_layout
    use iso_fortran_env, only: int64
    use mpi_memory_constraints, only: reason, memory_constraint
    implicit none (type, external)
    private
    public :: grant_source, rejection
    integer, parameter, public :: replies = reason
contains
    pure function grant_source(code) result(values)
        integer, intent(in) :: code
        integer(int64) :: values(1)
        values = code
    end function

    pure function rejection(limit) result(values)
        type(memory_constraint), intent(in) :: limit
        integer(int64) :: values(1)
        values = limit%failure()
    end function
end module mpi_grant_layout
