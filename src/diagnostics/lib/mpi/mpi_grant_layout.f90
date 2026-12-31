! The report also needs the scope responsible for a refusal or fallback.
module mpi_grant_layout
    use iso_fortran_env, only: int64
    use mpi_memory_constraints, only: reason, memory_constraint, missing, by_group, by_baseline
    implicit none (type, external)
    private
    public :: grant_source, rejection
    integer, parameter, public :: scope = reason+1, replies = scope
contains
    pure function grant_source(code) result(values)
        integer, intent(in) :: code
        integer(int64) :: values(2)
        values = code
        select case(code)
        case(missing)
            values(2) = by_group
        case(by_baseline)
            values(2) = missing
        end select
    end function

    pure function rejection(limit) result(values)
        type(memory_constraint), intent(in) :: limit
        integer(int64) :: values(2)
        values = [limit%failure(),limit%kind]
    end function
end module mpi_grant_layout
