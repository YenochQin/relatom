module sort_biorthogonal_mcp_interface
    use iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer, require_stream
    use biorthogonal_angular_cache, only: fail_cache_output
    use biorthogonal_budget, only: transfer_budget, serial_budget
    use transfer_groups, only: group_buffer, sort_allowance, prepare_group, collect_group, plan_scatter, scatter, write_group
    use transfer_storage, only: staging_bytes, scratch_live
    use iso_fortran_env, only: error_unit
    use transfer_storage, only: staging_peak, scratch_peak, scratch_written
    use memory_snapshot, only: observation
    use memory_budget, only: checked_add
    use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, scratch_read, counting_sort, &
        sorted_write, replay_scratch, trace_enabled, trace_records, report_group
    implicit none (type, external)
    private
    public :: sort_biorthogonal_mcp
contains
    subroutine sort_biorthogonal_mcp(counts, block_index, output, offsets, state_plan)
        integer(int64), intent(in) :: counts(:)
        integer, intent(in) :: block_index
        type(stream_writer), intent(inout) :: output
        integer(int64), intent(out) :: offsets(:)
        type(transfer_budget), optional, intent(in) :: state_plan
        type(transfer_budget) :: plan
        integer(int64) :: budget,initial,peak_disk
        integer :: group

        if (present(state_plan)) then
            plan = state_plan
        else
            plan = serial_budget(0,.false.)
            call plan%begin_block()
        end if
        budget = sort_allowance(plan,counts)
        initial = output%tell()
        peak_disk = checked_add(initial,scratch_peak)
        if (peak_disk < 0) call fail_cache_output("Biorthogonal file size overflow")
        do group = 1,size(counts)
            offsets(group) = output%tell()
            if (counts(group) == 0) then
                call output%append([0_int64,0_int64,0_int64])
                if (profile_enabled) call report_group(block_index,group,0_int64,0_int64)
            else
                call sort_group(group,counts(group),block_index,budget,output,plan,peak_disk)
            end if
            call require_stream(output)
            call update_peak(peak_disk,output%tell())
        end do
        if (scratch_live /= 0 .or. staging_bytes /= 0) call fail_cache_output("Incomplete biorthogonal staging")
        if (plan%detail) write(error_unit,'(*(g0))') "biorth block rank=",plan%rank," side=",plan%side, &
            " block=",block_index," budget_B=",trim(observation(budget))," staging_peak_B=",staging_peak, &
            " scratch_written_B=",scratch_written," scratch_peak_B=",scratch_peak," output_B=",output%tell()-initial, &
            " simultaneous_B=",peak_disk," empty_groups=",count(counts==0)
    end subroutine

    subroutine update_peak(peak,output_bytes)
        integer(int64), intent(inout) :: peak
        integer(int64), intent(in) :: output_bytes
        integer(int64) :: total
        total = checked_add(output_bytes,scratch_live)
        if (total < 0) call fail_cache_output("Biorthogonal file size overflow")
        peak = max(peak,total)
    end subroutine

    subroutine sort_group(group, n, block_index, budget, output, plan, peak_disk)
        type(transfer_budget), intent(in) :: plan
        integer(int64), intent(inout) :: peak_disk
        type(group_buffer) :: data
        type(stream_writer), intent(inout) :: output
        integer, intent(in) :: group, block_index
        integer(int64), intent(in) :: n
        integer(int64), intent(in) :: budget
        call prepare_group(data,group,n,block_index,budget,plan)
        call update_peak(peak_disk,output%tell())
        if (profile_enabled) call profile_start(scratch_read)
        call collect_group(data,n,group)
        if (profile_enabled) then
            call profile_stop(scratch_read)
            if (trace_enabled) call trace_records(block_index,group,data%bra,data%ket,data%labels,data%weights)
            call replay_scratch(block_index,group,data%bra,data%ket,data%labels,data%weights)
            call profile_start(counting_sort)
        end if
        call plan_scatter(data,group,n,block_index,budget,plan)
        call update_peak(peak_disk,output%tell())
        if (plan%detail) write(error_unit,'(*(g0))') "biorth group rank=",plan%rank," side=",plan%side, &
            " block=",block_index," group=",group," records=",n," span=",data%last_label-data%first_label+1, &
            " collect_B=",data%cost%collect," scatter_B=",data%cost%scatter," output_B=",data%cost%output, &
            " peak_B=",data%cost%peak," budget_B=",trim(observation(budget))
        call scatter(data,n)
        if (profile_enabled) then
            call profile_stop(counting_sort)
            call report_group(block_index,group,n,data%cost%peak)
            call profile_start(sorted_write)
        end if
        call write_group(data,n,output)
        if (profile_enabled) call profile_stop(sorted_write)
    end subroutine
end module sort_biorthogonal_mcp_interface
