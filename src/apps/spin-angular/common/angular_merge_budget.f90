! The generation grant covers one block. Reuse it only for the remaining
! sort objects, never for unrelated arrays released at the CSF boundary.
module angular_merge_budget
    use iso_fortran_env, only: int64,error_unit
    use angular_output, only: angular_writer,angular_parent
    use angular_runs, only: merge_bytes,choose_merge,radix_bytes
    use angular_sort_budget, only: sort_limits,sort_policy,auto_policy,report_policy
    use angular_sparse_storage, only: sparse_segment_length
    use coefficient_staging, only: coefficient_channel
    use memory_budget, only: checked_add,remaining,unknown,unlimited
    use memory_settings, only: observed_room,memory_report_mode,slurm_baseline
    use memory_snapshot, only: observation
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: merge_plan,measure_merge,plan_serial_merge,report_merge,channel_room

    type :: merge_plan
        integer(int64) :: live=0, pending=0, io=0
        integer(int64) :: minimum=0, target=0, reusable=0, workspace=0, pressure=unknown
        integer :: rank=0, block=0, members=1
        logical :: refresh=.false., adaptive=.true.
        character(24) :: source='reuse'
    end type
contains
    subroutine measure_merge(output,parent,channels,policy,limits,plan,prefix)
        type(angular_writer), intent(in) :: output
        type(angular_parent), intent(in) :: parent
        type(coefficient_channel), intent(in) :: channels(:)
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(in) :: limits
        type(merge_plan), intent(out) :: plan
        character(*), optional, intent(in) :: prefix
        integer :: i,fan,window
        integer(int64) :: cap,records,segment,retained,room,goal,fallback
        logical :: spilled

        plan%rank = output%header%rank
        plan%block = output%block
        plan%members = output%shared_ranks
        plan%adaptive = policy%mode /= report_policy
        records = 0
        spilled = .false.
        do i = 1,size(channels)
            associate(ch=>channels(i))
                records = checked_add(records,ch%appended)
                plan%live = plan%live+ch%runs%directory_bytes()
                if (ch%runs%variable) plan%pending = plan%pending+ch%runs%directory_bytes()-16*ch%batches
                if (ch%runs%retained > 0) then
                    spilled = .true.
                    plan%live = plan%live+ch%runs%resident_bytes()
                    goal = ch%runs%direct_bytes(1)
                    if (goal < 0) call fail_file_io("Angular merge",1,"Invalid resident fan-in",plan%block)
                    plan%minimum = max(plan%minimum,goal)
                else if (ch%batches > 0) then
                    spilled = .true.
                    plan%minimum = max(plan%minimum,merge_bytes(merge(2,0,ch%batches > 1),1))
                else if (allocated(ch%labels)) then
                    ! The restore copy coexists with the old capacity. The
                    ! equally long radix scratch is allocated after release.
                    plan%live = plan%live+20_int64*ch%capacity
                    plan%pending = plan%pending+20_int64*(ch%capacity-ch%appended)
                    goal = 20*ch%appended
                    if (ch%compacted .and. ch%appended > 1) goal = goal+radix_bytes
                    plan%minimum = max(plan%minimum,goal)
                end if
            end associate
        end do
        ! Keep all resident slots charged until their own channel is consumed.
        ! Only untouched slots count as outstanding physical commitments.
        retained = 0
        if (parent%block > 0) then
            records = checked_add(records,parent%dataset%current%contribution_count)
            retained = min(parent%dataset%current%contribution_count, &
                int(parent%dataset%file%header%segment_capacity,int64))
        end if
        if (records < 0) call fail_file_io("Angular merge",0,"Contribution count overflow",plan%block)
        if (records > 0) then
            ! The column ends and existing directory are live in the sample.
            ! Cover the untouched output segment, encode/decode and next
            ! directory growth. Later replacements have their own local check.
            segment = min(records,int(output%header%segment_capacity,int64))
            plan%pending = plan%pending+12*segment
            plan%io = sparse_segment_length(segment)
            if (retained > 0) plan%io = plan%io+12*retained+sparse_segment_length(retained)
            if (records > size(output%current%labels)) plan%io = plan%io+24*size(output%current%labels,kind=int64)+8
        end if
        cap = policy%cap
        if (cap == unlimited) cap = huge(0_int64)
        if (policy%mode /= auto_policy) cap = min(cap,limits%applied)
        if (limits%source == 'slurm_baseline') cap = min(cap,slurm_baseline)
        cap = remaining(cap,plan%live)
        plan%reusable = min(cap,remaining(limits%applied,plan%live))
        plan%workspace = plan%reusable
        plan%target = plan%minimum
        if (cap < plan%minimum .or. (policy%cap >= 0 .and. policy%cap < plan%live)) then
            plan%source = 'cap_shortfall'
            return
        end if
        if (.not. spilled) then
            plan%workspace = min(plan%workspace,plan%minimum)
            return
        end if
        fallback = plan%minimum
        if (plan%adaptive) then
            room = observed_room(pressure=.true.,shared_ranks=plan%members,prefix=prefix)
            plan%pressure = remaining(room,plan%pending+plan%io)
            if (plan%pressure >= 0) then
                cap = min(cap,max(plan%minimum,plan%pressure))
                plan%workspace = min(plan%workspace,cap)
            else
                cap = min(cap,max(plan%minimum,plan%workspace))
            end if
        end if
        ! Ask for more only when another fan-in can remove a materialized
        ! pass. Two-way windows can shrink within the existing allowance.
        do i = 1,size(channels)
            associate(ch=>channels(i))
                if (ch%runs%retained > 0) then
                    goal = min(cap,ch%runs%direct_bytes(ch%runs%window_capacity))
                    plan%target = max(plan%target,goal)
                    cycle
                end if
                if (ch%batches == 1) then
                    goal = min(cap,merge_bytes(0,ch%runs%window_capacity))
                    plan%target = max(plan%target,goal)
                    fallback = max(fallback,goal)
                    cycle
                end if
                if (ch%batches == 0) cycle
                call choose_merge(ch%batches,ch%runs%window_capacity,cap,fan,window)
                fallback = max(fallback,merge_bytes(2,ch%runs%window_capacity))
                goal = merge_bytes(fan,window)
                plan%target = max(plan%target,goal)
                if (fan > 2 .and. goal > plan%workspace) plan%refresh = .true.
            end associate
        end do
        plan%workspace = min(plan%workspace,plan%target)
        ! An emergency generation batch does not constitute a wider grant.
        if (limits%source == 'unknown_headroom') plan%workspace = min(plan%workspace,fallback)
        plan%refresh = plan%adaptive .and. (plan%refresh .or. plan%workspace < plan%minimum .or. &
            limits%source == 'unknown_headroom' .or. (plan%pressure >= 0 .and. plan%pressure < plan%minimum))
    end subroutine

    ! Called only at the serial block boundary. The new allowance replaces
    ! the old one and the scheduler fallback must also cover live capacity.
    subroutine plan_serial_merge(plan,prefix)
        type(merge_plan), intent(inout) :: plan
        character(*), optional, intent(in) :: prefix
        integer(int64) :: room
        character(24) :: source
        if (plan%refresh) then
            room = observed_room(source=source,prefix=prefix,operation='merge',block=plan%block, &
                cache_workspace=plan%pending+plan%io)
            if (room >= 0) then
                room = remaining(room,plan%pending+plan%io)
                if (source == 'slurm_baseline') room = min(room,remaining(slurm_baseline,plan%live))
                plan%workspace = min(room,plan%target)
                plan%source = 'renewed'
            else
                plan%source = 'previous_only'
            end if
        end if
        call report_merge(plan)
        if (plan%workspace < plan%minimum) then
            write(error_unit,'(*(g0))') 'Angular merge block=',plan%block,' deficit_B=',plan%minimum-plan%workspace
            call fail_file_io("Angular merge",0,"Insufficient workspace",plan%block)
        end if
    end subroutine

    integer(int64) function channel_room(plan,channel) result(bytes)
        type(merge_plan), intent(in) :: plan
        type(coefficient_channel), optional, intent(in) :: channel
        integer(int64) :: room,minimum
        bytes = plan%workspace
        if (.not. plan%adaptive) return
        room = observed_room(pressure=.true.,shared_ranks=plan%members)
        minimum = merge_bytes(2,1)
        if (present(channel)) then
            if (channel%runs%retained > 0) minimum = channel%runs%direct_bytes(1)
        end if
        if (room >= 0) bytes = min(bytes,max(minimum,remaining(room,plan%pending+plan%io)))
    end function

    subroutine report_merge(plan)
        type(merge_plan), intent(in) :: plan
        if (memory_report_mode() == 0) return
        write(error_unit,'(*(g0))') 'memory stage=merge rank=',plan%rank,' block=',plan%block, &
            ' local_ranks=',plan%members,' live_B=',plan%live,' pending_B=',plan%pending,' io_B=',plan%io, &
            ' minimum_B=',plan%minimum,' target_B=',plan%target,' reusable_B=',plan%reusable, &
            ' pressure_room_B=',trim(observation(plan%pressure)),' workspace_B=',plan%workspace,' source=',trim(plan%source)
    end subroutine
end module angular_merge_budget
