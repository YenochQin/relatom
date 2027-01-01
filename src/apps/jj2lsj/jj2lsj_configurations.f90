! Block-local index for LS basis construction. Group order is first occurrence in jj order.
module jj2lsj_configurations
    ! Module dependencies
    use iso_fortran_env, only: int64, real64
    use memory_settings, only: growth_room
    use csf_quantum_queries, only: csf_occupation, csf_parity_code, csf_total_j_code
    implicit none (type, external)

    ! Module interface
    private
    public :: index_configurations, shell_occupations

    ! Module constants
    integer(int64), parameter :: default_integer_bytes = storage_size(0)/8
    integer(int64), parameter :: int64_bytes = storage_size(0_int64)/8
    integer(int64), parameter :: small_index_bytes = 64_int64*1024

    ! Derived types
    type, public :: row_candidates
        ! Components
        integer, allocatable :: members(:)
        integer(int64), allocatable :: member_offset(:), row_offset(:)
        logical, allocatable :: restricted(:)
    contains
        ! Type-bound procedures
        procedure :: enabled
        procedure :: clear
        procedure :: select_columns
    end type

    ! Module interface
    public :: prepare_candidates

    ! Derived types
    type, public :: configuration_groups
        ! Components
        integer, allocatable :: occupation(:,:)     ! All shells, including the closed core.
        integer, allocatable :: column_group(:)     ! Indexed by position in retained_csfs.
        integer, allocatable :: members(:)          ! Global jj indices, stable within a group.
        integer(int64), allocatable :: member_offset(:), row_offset(:) ! Zero-based prefixes.
        integer(int64) :: probes = 0
    end type
contains
    ! Preparation keeps the flags only when at least one group can be restricted.
    pure recursive logical function enabled(self)
        ! Arguments
        class(row_candidates), intent(in) :: self

        enabled = allocated(self%restricted)
    end function enabled

    ! The coordinator clears the directory only while no row holds a member view.
    subroutine clear(self)
        ! Arguments
        class(row_candidates), intent(inout) :: self

        if (allocated(self%restricted)) deallocate(self%restricted)
        if (allocated(self%members)) deallocate(self%members)
        if (allocated(self%member_offset)) deallocate(self%member_offset)
        if (allocated(self%row_offset)) deallocate(self%row_offset)
    end subroutine clear

    ! The first non-core shell has a special kernel, without the later occupation
    ! check. Starting at the NEXT shell, find the first occupied shell (or end).
    ! A unique position proves that every outside column mismatches before any
    ! common occupied shell can leave a small nonzero product below the cutoff.
    subroutine prepare_candidates(groups, first_shell, candidates)
        ! Arguments
        type(configuration_groups), intent(inout) :: groups
        integer, intent(in) :: first_shell
        type(row_candidates), intent(out) :: candidates

        ! Local declarations
        integer :: group, shell, n, status
        integer :: owner(size(groups%occupation,1)+1)

        n = size(groups%row_offset)-1
        if (n < 2 .or. first_shell >= size(groups%occupation,1)) return
        owner = 0
        do group = 1, n
            do shell = first_shell+1, size(groups%occupation,1)
                if (groups%occupation(shell,group) /= 0) exit
            end do
            ! Include groups without LS rows: their jj columns still contribute.
            owner(shell) = merge(group, -1, owner(shell) == 0)
        end do

        ! Reuse the space released by the column-to-group map for the per-group flags.
        if (allocated(groups%column_group)) deallocate(groups%column_group)
        allocate(candidates%restricted(n), stat=status)
        if (status /= 0) return
        candidates%restricted = .false.
        do shell = first_shell+1, size(owner)
            group = owner(shell)
            if (group <= 0) cycle
            ! For occupation 0 or 1 the first kernel returns only zero or +/-one.
            ! Larger occupations can invoke angular algebra before the mismatch.
            if (groups%occupation(first_shell,group) > 1) cycle
            if (groups%row_offset(group) == groups%row_offset(group-1)) cycle
            candidates%restricted(group) = .true.
        end do
        if (.not. any(candidates%restricted)) then
            call candidates%clear()
            return
        end if
        call move_alloc(groups%members, candidates%members)
        call move_alloc(groups%member_offset, candidates%member_offset)
        call move_alloc(groups%row_offset, candidates%row_offset)
    end subroutine

    ! Locate the first group ending at or after this one-based LS row. Equal
    ! offsets represent empty groups. Both lists preserve the original jj order.
    recursive subroutine select_columns(self, row, retained, columns)
        ! Module dependencies
        use, intrinsic :: ieee_arithmetic, only: ieee_get_rounding_mode, ieee_round_type, ieee_nearest, &
            ieee_support_rounding, ieee_support_underflow_control, ieee_get_underflow_mode, operator(==)

        ! Arguments
        class(row_candidates), target, intent(in) :: self
        integer, intent(in) :: row
        integer, target, intent(in) :: retained(:)
        integer, pointer, intent(out) :: columns(:)

        ! Local declarations
        integer :: low, high, mid
        type(ieee_round_type) :: rounding
        logical :: gradual

        columns => retained
        if (.not. self%enabled()) return
        low = 1
        high = size(self%restricted)
        do while (low < high)
            mid = low + (high-low)/2
            if (self%row_offset(mid) < row) then
                low = mid+1
            else
                high = mid
            end if
        end do
        if (.not. self%restricted(low)) return
        if (.not. ieee_support_rounding(ieee_nearest)) return
        call ieee_get_rounding_mode(rounding)
        if (.not. (rounding == ieee_nearest)) return
        if (.not. ieee_support_underflow_control(0.0_real64)) return
        call ieee_get_underflow_mode(gradual)
        if (.not. gradual) return
        columns => self%members(self%member_offset(low-1)+1:self%member_offset(low))
    end subroutine

    subroutine shell_occupations(column, orbital_shell, occupation)
        ! Arguments
        integer, intent(in) :: column, orbital_shell(:)
        integer, intent(out) :: occupation(:)

        ! Local declarations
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
        ! Arguments
        integer, intent(in) :: columns(:), orbital_shell(:), shell_count, closed_count
        integer(int64), intent(in) :: budget
        integer, intent(out) :: representatives(:), group_count
        type(configuration_groups), intent(out) :: groups

        ! Local declarations
        integer(int64) :: bytes, n, upper_bound

        ! Even if each column starts a group, at most two occupation tables coexist
        ! during growth. Avoid sampling the host for a bounded small allocation.
        n = size(columns, kind=int64)
        upper_bound = default_integer_bytes*(3*n + shell_count + 2*n*shell_count) + 2*int64_bytes*(n+1)
        bytes = min(budget, upper_bound)
        if (bytes > small_index_bytes) bytes = min(bytes, growth_room())
        if (.not. try_index(columns, orbital_shell, shell_count, closed_count, bytes, representatives, group_count, groups)) then
            groups = configuration_groups()
            group_count = 0
        end if
    end subroutine

    function try_index(columns, orbital_shell, shell_count, closed_count, budget, &
            representatives, group_count, groups) result(complete)
        ! Arguments
        integer, intent(in) :: columns(:), orbital_shell(:), shell_count, closed_count
        integer(int64), intent(in) :: budget
        integer, intent(out) :: representatives(:), group_count
        type(configuration_groups), intent(out) :: groups

        ! Local declarations
        integer, allocatable :: group_workspace(:), key(:), enlarged(:,:)
        integer(int64) :: n, position, capacity, next_capacity, hash, slot, group, fixed_bytes, key_bytes
        integer :: status, column, first_open, two_j, parity, shell, representative

        ! Function result
        logical :: complete

        complete = .false.
        group_count = 0
        n = size(columns, kind=int64)
        if (n == 0) return
        first_open = closed_count + 1
        capacity = min(n, 16_int64)
        fixed_bytes = default_integer_bytes * (3*n + shell_count)
        key_bytes = default_integer_bytes * shell_count
        if (fixed_bytes + key_bytes*capacity > budget) return
        allocate(group_workspace(n), key(shell_count), groups%column_group(n), groups%members(n), &
            groups%occupation(shell_count,capacity), stat=status)
        if (status /= 0) return
        ! The member buffer holds the next group number in each bucket chain.
        associate (bucket_head => group_workspace, next_group => groups%members)
            bucket_head = 0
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
                group = bucket_head(slot)
                do while (group /= 0)
                    groups%probes = groups%probes + 1
                    representative = representatives(group)
                    if (csf_total_j_code(representative)-1 == two_j) then
                        if (csf_parity_code(representative) == parity) then
                            if (all(groups%occupation(first_open:,group) == key(first_open:))) exit
                        end if
                    end if
                    group = next_group(group)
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
                    next_group(group) = bucket_head(slot)
                    bucket_head(slot) = group_count
                end if
                groups%column_group(position) = int(group)
            end do
        end associate

        ! Reuse the bucket heads for counts, then for the number of members placed.
        if (fixed_bytes + key_bytes*capacity + 2*int64_bytes*(group_count+1_int64) > budget) return
        allocate(groups%member_offset(0:group_count), groups%row_offset(0:group_count), stat=status)
        if (status /= 0) return
        associate (member_count => group_workspace(:group_count))
            member_count = 0
            do position = 1, n
                group = groups%column_group(position)
                member_count(group) = member_count(group) + 1
            end do
            groups%member_offset(0) = 0
            do group = 1, group_count
                groups%member_offset(group) = groups%member_offset(group-1) + member_count(group)
            end do
        end associate

        ! The cursor counts entries placed within each group in retained column order.
        associate (write_cursor => group_workspace(:group_count), ordered_members => groups%members)
            write_cursor = 0
            do position = 1, n
                group = groups%column_group(position)
                write_cursor(group) = write_cursor(group) + 1
                ordered_members(groups%member_offset(group-1) + write_cursor(group)) = columns(position)
            end do
        end associate
        groups%row_offset(0) = 0
        complete = .true.
    end function
end module jj2lsj_configurations
