! Serial compares a word count. MPI compares the largest local entry count.
module ci_storage_plan
    use iso_fortran_env, only: int64
    use memory_budget, only: checked_add, invalid, unknown
    use solver_memory, only: ci_direct, ci_disk, ci_sparse, ci_dense
    implicit none (type, external)
    private
    public :: choose_ci_storage
    type, public :: ci_choice
        integer :: storage=-1,limit=0
        integer(int64) :: tested=invalid,dense_threshold=unknown,maximum=invalid
        logical :: parallel=.false.
    end type

contains
    pure function choose_ci_storage(n,direct_limit,maximum,limit,parallel,ranks) result(choice)
        integer, intent(in) :: n,direct_limit,limit,ranks
        integer(int64), intent(in) :: maximum
        logical, intent(in) :: parallel
        type(ci_choice) :: choice

        choice%limit = limit
        choice%parallel = parallel
        choice%maximum = maximum
        if (n < 1 .or. ranks < 1 .or. maximum < 0) return
        if (n <= direct_limit) then
            choice%storage = ci_direct
            choice%tested = n
            choice%limit = direct_limit
            return
        end if
        if (choice%parallel) then
            choice%tested = choice%maximum
            choice%dense_threshold = ((int(n,int64)+ranks-1)/ranks)*((int(n,int64)+1)/2)
        else
            choice%tested = checked_add(maximum,maximum/2+mod(maximum,2_int64)+n+1_int64)
            if (choice%tested < 0) return
        end if
        if (choice%tested > choice%limit) then
            choice%storage = ci_disk
        else if (.not. choice%parallel) then
            choice%storage = ci_sparse
        else if (choice%maximum < choice%dense_threshold) then
            choice%storage = ci_sparse
        else
            choice%storage = ci_dense
        end if
    end function
end module ci_storage_plan
