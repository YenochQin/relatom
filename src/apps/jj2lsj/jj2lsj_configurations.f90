! Block-local index for LS basis construction. Group order is first occurrence in jj order.
module jj2lsj_configurations
    use iso_fortran_env, only: int64
    use memory_settings, only: growth_room
    use csf_quantum_queries, only: csf_occupation, csf_parity_code, csf_total_j_code
    implicit none (type, external)
    private
    public :: index_configurations, shell_occupations

    integer(int64), parameter :: word = storage_size(0)/8, wide = storage_size(0_int64)/8
    integer(int64), parameter :: small_index_bytes = 64_int64*1024

    type, public :: configuration_groups
        integer, allocatable :: occupation(:,:)     ! All shells, including the closed core.
        integer, allocatable :: column_group(:)     ! Indexed by position in retained_csfs.
        integer, allocatable :: members(:)          ! Global jj indices, stable within a group.
        integer(int64), allocatable :: member_offset(:), row_offset(:) ! Zero-based prefixes.
        integer(int64) :: probes = 0
    end type
contains
    subroutine shell_occupations(column, orbital_shell, occupation)
        integer, intent(in) :: column, orbital_shell(:)
        integer, intent(out) :: occupation(:)
        integer :: orbital, shell

        occupation = 0
        do orbital = 1, size(orbital_shell)
            shell = orbital_shell(orbital)
            occupation(shell) = occupation(shell) + csf_occupation(orbital, column)
        end do
    end subroutine

    ! Representatives are mandatory for both paths. Discard the optional index as a unit
    ! if its allocation fails or the next increment would exceed the workspace budget.
    subroutine index_configurations(columns, orbital_shell, shell_count, closed_count, budget, &
            representatives, group_count, groups)
        integer, intent(in) :: columns(:), orbital_shell(:), shell_count, closed_count
        integer(int64), intent(in) :: budget
        integer, intent(out) :: representatives(:), group_count
        type(configuration_groups), intent(out) :: groups
        integer(int64) :: bytes, n, upper_bound

        ! Even if each column starts a group, at most two occupation tables coexist
        ! during growth. Avoid sampling the host for a bounded small allocation.
        n = size(columns, kind=int64)
        upper_bound = word*(3*n + shell_count + 2*n*shell_count) + 2*wide*(n+1)
        bytes = min(budget, upper_bound)
        if (bytes > small_index_bytes) bytes = min(bytes, growth_room())
        if (.not. try_index(columns, orbital_shell, shell_count, closed_count, bytes, representatives, group_count, groups)) then
            groups = configuration_groups()
            group_count = 0
        end if
    end subroutine

    function try_index(columns, orbital_shell, shell_count, closed_count, budget, &
            representatives, group_count, groups) result(complete)
        integer, intent(in) :: columns(:), orbital_shell(:), shell_count, closed_count
        integer(int64), intent(in) :: budget
        integer, intent(out) :: representatives(:), group_count
        type(configuration_groups), intent(out) :: groups
        integer, allocatable :: heads(:), key(:), enlarged(:,:)
        integer(int64) :: n, position, capacity, next_capacity, hash, slot, group, fixed_bytes, key_bytes
        integer :: status, column, first_open, two_j, parity, shell, representative
        logical :: complete

        complete = .false.
        group_count = 0
        n = size(columns, kind=int64)
        if (n == 0) return
        first_open = closed_count + 1
        capacity = min(n, 16_int64)
        fixed_bytes = word * (3*n + shell_count)
        key_bytes = word * shell_count
        if (fixed_bytes + key_bytes*capacity > budget) return
        allocate(heads(n), key(shell_count), groups%column_group(n), groups%members(n), &
            groups%occupation(shell_count,capacity), stat=status)
        if (status /= 0) return
        heads = 0
        do position = 1, n
            column = columns(position)
            call shell_occupations(column, orbital_shell, key)
            two_j = csf_total_j_code(column) - 1
            parity = csf_parity_code(column)
            ! Reduce each step before multiplying again. The hash only selects a chain.
            hash = 2_int64*two_j + merge(1, 0, parity > 0)
            do shell = first_open, shell_count
                hash = modulo(65599_int64*hash + key(shell), 2147483647_int64)
            end do
            slot = modulo(hash, n) + 1
            group = heads(slot)
            do while (group /= 0)
                groups%probes = groups%probes + 1
                representative = representatives(group)
                if (csf_total_j_code(representative)-1 == two_j) then
                    if (csf_parity_code(representative) == parity) then
                        if (all(groups%occupation(first_open:,group) == key(first_open:))) exit
                    end if
                end if
                group = groups%members(group)
            end do
            if (group == 0) then
                if (group_count == capacity) then
                    next_capacity = min(n, 2*capacity)
                    if (fixed_bytes + key_bytes*(capacity + next_capacity) > budget) return
                    allocate(enlarged(shell_count,next_capacity), stat=status)
                    if (status /= 0) return
                    enlarged(:,:capacity) = groups%occupation
                    call move_alloc(enlarged, groups%occupation)
                    capacity = next_capacity
                end if
                group_count = group_count + 1
                group = group_count
                representatives(group) = column
                groups%occupation(:,group) = key
                ! Until grouping is complete, use the member buffer as chain links.
                groups%members(group) = heads(slot)
                heads(slot) = group_count
            end if
            groups%column_group(position) = int(group)
        end do

        ! Reuse the bucket heads for counts, then for the number of members placed.
        if (fixed_bytes + key_bytes*capacity + 2*wide*(group_count+1_int64) > budget) return
        allocate(groups%member_offset(0:group_count), groups%row_offset(0:group_count), stat=status)
        if (status /= 0) return
        heads(:group_count) = 0
        do position = 1, n
            group = groups%column_group(position)
            heads(group) = heads(group) + 1
        end do
        groups%member_offset(0) = 0
        do group = 1, group_count
            groups%member_offset(group) = groups%member_offset(group-1) + heads(group)
        end do
        heads(:group_count) = 0
        do position = 1, n
            group = groups%column_group(position)
            heads(group) = heads(group) + 1
            groups%members(groups%member_offset(group-1) + heads(group)) = columns(position)
        end do
        groups%row_offset(0) = 0
        complete = .true.
    end function
end module jj2lsj_configurations
