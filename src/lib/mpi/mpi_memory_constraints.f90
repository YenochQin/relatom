module mpi_memory_constraints
    use iso_fortran_env, only: int64
    use memory_budget, only: unknown, memory_decision
    implicit none (type, external)
    private
    type, public :: memory_request
        integer(int64) :: mandatory = 0, pending = 0, demand = 0
        ! One shared allocation, charged to the domain leader's group.
        ! Each attaching rank includes the mapping in its own address demand.
        integer(int64) :: shared = 0, shared_pending = 0
        ! Opt in only for automatic sort and contraction caches. A missing
        ! quota observation must still reject all other requests.
        integer(int64) :: baseline = unknown
    end type
    type, public :: allocation_result
        integer(int64) :: elastic = unknown, deficit = 0, shared_free = unknown
        integer(int64) :: host_free = unknown
        logical :: job_ready = .false.
        character(32) :: source = 'unknown_headroom'
    end type

    ! Portable integer wire layout; do not transmit Fortran derived-type padding.
    integer, parameter, public :: required=1, pending=2, demand=3, shared=4, shared_pending=5, address=6, &
        scheduled=7, root_visible=8, baseline=9, quota=10, fields=10
    integer, parameter, public :: legacy_membership=2, by_baseline=9
    integer, parameter, public :: grant=1, deficit=2, group_free=3, reason=4
    integer, parameter, public :: by_demand=1, by_host=2, by_group=3, by_address=4, missing=5, overflow=6, shortfall=7, reserve=8
    character(24), parameter, public :: names(*) = [character(24) :: 'rank_limit','host','cgroup','address_space', &
        'unknown_headroom','invalid_requirements','mandatory_shortfall','reserve_shortfall','slurm_baseline']

    type, public :: memory_constraint
        integer :: kind
        integer(int64) :: committed, needed
        type(memory_decision) :: budget
    contains
        procedure :: failure
    end type
contains
    pure integer function failure(self) result(code)
        class(memory_constraint), intent(in) :: self
        if (self%budget%deficit > 0) then
            code = merge(shortfall,reserve,self%budget%source == 'mandatory_shortfall')
        else
            code = merge(overflow,missing,min(self%needed,self%committed) < 0)
        end if
    end function
end module mpi_memory_constraints
