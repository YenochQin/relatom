module memory_snapshot
    use iso_fortran_env, only: int64
    use memory_budget, only: remaining
    use memory_resources, only: snapshot => resource_limits, group_identity, group_charge, group_walk, &
        read_process, read_identity, read_assignment, parse_size, legacy_sort_headroom, read_domain_limit, &
        begin_groups, next_group, apply_level, end_groups, charge_keys, read_counters, apply_credit
    implicit none (type, external)
    private
    public :: snapshot, group_identity, sample_memory, parse_size, legacy_sort_headroom, group_headroom
contains
    subroutine working_usage(path,level)
        character(*), intent(in) :: path
        type(group_charge), intent(inout) :: level
        integer(int64) :: counters(size(charge_keys))
        call read_counters(path,level,charge_keys,counters)
        call apply_credit(level,counters)
    end subroutine

    integer(int64) function group_headroom(path,root_visible) result(bytes)
        character(*), intent(in) :: path
        logical, intent(in) :: root_visible
        type(group_charge) :: level
        call read_domain_limit(path,root_visible,level)
        if (level%hard >= 0) call working_usage(path,level)
        bytes = remaining(level%hard,level%used)
    end function

    subroutine sample_memory(data,identity)
        type(snapshot), intent(out) :: data
        type(group_identity), optional, intent(out) :: identity
        type(group_walk) :: walk
        type(group_charge) :: level
        character(:), allocatable :: path

        call read_process('/proc',data)
        if (present(identity)) then
            call read_identity('',data,identity)
        else
            call begin_groups('',data,walk)
            do while (next_group(walk,.false.,level,path))
                if (level%hard >= 0 .or. level%high >= 0) call working_usage(path,level)
                call apply_level(walk,data,level,.false.)
            end do
            call end_groups(walk,data,.false.)
        end if
        call read_assignment(data)
    end subroutine
end module memory_snapshot
