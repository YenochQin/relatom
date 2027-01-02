module angular_mpi_block
    use ci_cache_io, only: order_event, writing_order
    use iso_fortran_env, only: int64
    use mpi_f08, only: mpi_comm, mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_shared_csf_descriptors, only: local_csf_ranks
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_run_logging, only: csf_progress_reporter
    use angular_output, only: angular_writer, angular_parent
    use angular_generation, only: angular_block, begin_generation, generate_column, finish_window, patch_block
    use angular_window_prefix, only: import_window_prefix
    use angular_sort_budget, only: sort_policy, sort_limits
    use angular_sort_budget_mpi, only: plan_sort_budget
    use mcp_generation_options, only: max_coulomb_multipole_rank
    use orbital_csf_basis, only: csf_count
    use terminal_output, only: report_sorted_coefficients, report_pair_counts
    use write_mcp_sparsity_summary_mpi_interface, only: write_mcp_sparsity_summary_mpi
    implicit none (type, external)
    private
    public :: prepare_mpi, generate_mpi, finish_mpi, report_mpi
contains
    subroutine prepare_mpi(work,output,index,reuse,memory_domain,policy,retained_columns)
        type(angular_block), intent(out) :: work
        type(angular_writer), intent(inout) :: output
        integer, intent(in) :: index
        type(angular_parent), intent(in) :: reuse
        type(mpi_comm), intent(in) :: memory_domain
        type(sort_policy), intent(in) :: policy
        integer(int64), intent(out) :: retained_columns
        type(sort_limits) :: limits
        if (csf_count >= huge(0)-mpi_process_count) &
            call fail_input_io_mpi(0,output%stream%handle(), "spin-angular CSF column loop exceeds integer range")
        call begin_generation(output,index)
        ! Agree the window budget before the unequal local pair loops.
        call plan_sort_budget(memory_domain,policy,index,2+max_coulomb_multipole_rank, &
            mpi_rank,mpi_process_count,csf_count,local_csf_ranks,limits)
        call work%tiles%start(output%header,output%current,index,limits%applied,work%structure,output%stream)
        retained_columns = 0
        if (reuse%block > 0) then
            retained_columns = reuse%dataset%file%blocks(reuse%block)%local_columns
            if (writing_order) call order_event(index,reuse%block,-1,reuse%orbitals,0.0d0)
            call import_window_prefix(work%tiles,output,reuse,work%structure)
            work%position = work%structure%count
        end if
    end subroutine

    subroutine generate_mpi(work,output,retained_columns,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer(int64), intent(in) :: retained_columns
        integer(int64), intent(out) :: generated(31:)
        integer :: first_column,column
        type(csf_progress_reporter) :: progress
        first_column = 1+mpi_rank+int(retained_columns)*mpi_process_count
        generated = 0
        do column=first_column,csf_count,mpi_process_count
            if (mpi_rank == 0) call progress%report("Angular coefficients",output%block,column,csf_count,distributed=.true.)
            call generate_column(work,output,column,generated)
        end do
    end subroutine

    subroutine finish_mpi(work,output,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer(int64), intent(in) :: generated(31:)
        call finish_window(work,output,generated)
        call write_mcp_sparsity_summary_mpi(work%structure%count,csf_count,output%block)
        call patch_block(work,output)
    end subroutine

    subroutine report_mpi(work,output,reuse,retained_columns,generated)
        type(angular_block), intent(in) :: work
        type(angular_writer), intent(in) :: output
        type(angular_parent), intent(in) :: reuse
        integer(int64), intent(in) :: retained_columns,generated(31:)
        integer(int64) :: reused_pairs, generated_pairs, local_columns
        integer(int64) :: local_sorted_counts(4), block_sorted_counts(4)
        integer :: reduction_status
        if (allocated(reuse%blocks)) then
            ! Full interaction visits every row through the diagonal of each owned column.
            local_columns = max(0,(csf_count+mpi_process_count-1-mpi_rank)/mpi_process_count)
            reused_pairs = retained_columns*(mpi_rank+1) + retained_columns*(retained_columns-1)/2*mpi_process_count
            generated_pairs = local_columns*(mpi_rank+1) + local_columns*(local_columns-1)/2*mpi_process_count - reused_pairs
            call report_pair_counts("LBL",output%block,mpi_rank,reused_pairs,"regular_pair_visits",generated_pairs)
        end if
        ! Reduce the T and V counts only after all local channels have been sorted and written.
        local_sorted_counts = [generated(31), sum(generated(32:)), work%sorted_groups]
        call mpi_reduce(local_sorted_counts, block_sorted_counts, size(local_sorted_counts), mpi_integer8, mpi_sum, &
            0, mpi_comm_world, reduction_status)
        if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, output%stream%handle(), &
            "spin-angular sort summary reduction")
        if (mpi_rank == 0) then
            call report_sorted_coefficients(output%block, block_sorted_counts(1), block_sorted_counts(2), &
                block_sorted_counts(3:4))
        end if
    end subroutine
end module angular_mpi_block
