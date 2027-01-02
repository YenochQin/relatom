module angular_serial_block
    use ci_cache_io, only: order_event, writing_order
    use iso_fortran_env, only: int64, real64
    use angular_generation, only: angular_block, begin_generation, generate_column, skip_pair, finish_window, patch_block
    use angular_output, only: angular_writer
    use angular_sort_budget, only: plan_channel_budget, read_sort_policy, sort_limits, sort_policy
    use angular_pair_operations, only: reserve_position
    use angular_pairs, only: emit_scalar, emit_coulomb
    use rangular_reuse, only: reuse_requested, load_reused_pair
    use csf_progress, only: csf_progress_reporter
    use orbital_csf_basis, only: csf_count, csf_subshell_occupations
    use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes
    use mcp_generation_options, only: max_coulomb_multipole_rank
    use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary
    implicit none (type, external)
    private
    public :: prepare_serial, generate_serial, release_serial_descriptors, finish_serial
contains
    subroutine prepare_serial(work,output,index)
        type(angular_block), intent(out) :: work
        type(angular_writer), intent(inout) :: output
        integer, intent(in) :: index
        type(sort_policy) :: policy
        type(sort_limits) :: limits
        call begin_generation(output,index)
        policy = read_sort_policy()
        call plan_channel_budget(2+max_coulomb_multipole_rank,1,0,index,policy,limits,columns=csf_count)
        call work%tiles%start(output%header,output%current,index,limits%applied,work%structure,output%stream)
    end subroutine

    subroutine generate_serial(work,output,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer(int64), intent(out) :: generated(31:)
        integer :: column
        type(csf_progress_reporter) :: progress
        generated = 0
        do column=1,csf_count
            if (reuse_requested) then
                call cached_column(work,output,column,generated)
            else
                call generate_column(work,output,column,generated)
            end if
            call progress%report("Angular coefficients",output%block,column,csf_count)
        end do
    end subroutine

    subroutine cached_column(work,output,column,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer, intent(in) :: column
        integer(int64), intent(inout) :: generated(31:)
        integer :: row,previous,orbital_a,orbital_b
        real(real64) :: scalar
        associate(tiles=>work%tiles,structure=>work%structure,position=>work%position)
            if (writing_order) call order_event(output%block,column,0,[0],0.0_real64)
            do row = 1, column
                if (skip_pair(output%block,column,row)) cycle
                previous = position
                if (row == column) call reserve_position(structure,output%block,column,row,position)
                call load_reused_pair(column,row,orbital_a,orbital_b,scalar)
                if (row /= column) then
                    if (orbital_a /= 0) call emit_scalar(tiles,structure,column,row,position,generated, &
                        orbital_a,orbital_b,scalar)
                end if
                call emit_coulomb(tiles,structure,column,row,position,generated,previous)
                if (structure%pending == tiles%width) &
                    call tiles%flush(output%header,output%current,structure,output%stream,output%staging_path)
            end do
        end associate
    end subroutine

    subroutine release_serial_descriptors()
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)
    end subroutine

    subroutine finish_serial(work,output,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer(int64), intent(in) :: generated(31:)
        call finish_window(work,output,generated)
        call write_mcp_sparsity_summary(work%structure%count,csf_count,output%block)
        call patch_block(work,output)
    end subroutine
end module angular_serial_block
