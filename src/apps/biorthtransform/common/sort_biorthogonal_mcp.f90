module sort_biorthogonal_mcp_interface
    use iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer, require_stream
    use biorthogonal_angular_cache, only: fail_cache_output
    use biorthogonal_budget, only: transfer_budget, serial_budget
    use transfer_groups, only: group_buffer, sort_allowance, prepare_group, collect_group, plan_scatter, scatter, write_group
    use transfer_storage, only: staging_bytes, scratch_live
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
        integer(int64) :: budget
        integer :: group

        if (present(state_plan)) then
            plan = state_plan
        else
            plan = serial_budget(.false.)
            call plan%begin_block()
        end if
        budget = sort_allowance(plan,counts)
        do group = 1,size(counts)
            offsets(group) = output%tell()
            if (counts(group) == 0) then
                call output%append([0_int64,0_int64,0_int64])
            else
                call sort_group(group,counts(group),block_index,budget,output,plan)
            end if
            call require_stream(output)
        end do
        if (scratch_live /= 0 .or. staging_bytes /= 0) call fail_cache_output("Incomplete biorthogonal staging")
    end subroutine

    subroutine sort_group(group, n, block_index, budget, output, plan)
        type(transfer_budget), intent(in) :: plan
        type(group_buffer) :: data
        type(stream_writer), intent(inout) :: output
        integer, intent(in) :: group, block_index
        integer(int64), intent(in) :: n
        integer(int64), intent(in) :: budget
        call prepare_group(data,group,n,block_index,budget,plan)
        call collect_group(data,n,group)
        call plan_scatter(data,group,n,block_index,budget,plan)
        call scatter(data,n)
        call write_group(data,n,output)
    end subroutine
end module sort_biorthogonal_mcp_interface
