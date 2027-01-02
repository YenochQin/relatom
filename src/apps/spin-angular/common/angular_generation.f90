! A block owns its pending rows and bounded writer. Automatic contribution
! counts have one entry per physical channel in both execution modes.
module angular_generation
    use ci_cache_io, only: order_event, writing_order
    use iso_fortran_env, only: int64, real64
    use angular_output, only: angular_writer
    use angular_window_writer, only: window_builder
    use angular_columns, only: sparse_columns
    use angular_pairs, only: emit_scalar, emit_coulomb
    use angular_pair_operations, only: reserve_position, scalar_pair, coulomb_pair
    use level_symmetry_metadata, only: packed_block_symmetries
    use orbital_csf_basis, only: csf_count
    use grasp_parameters, only: max_orbitals
    use input_error_handling, only: fail_file_io
    use calculation_file_units, only: summary_output_unit
    use csf_block_cutoffs, only: active_csf_cutoffs
    use mcp_generation_options, only: max_coulomb_multipole_rank, use_first_order_restriction
    implicit none (type, external)
    private
    public :: begin_generation, skip_pair, generate_column, report_generated, finish_window, patch_block

    type, public :: angular_block
        type(window_builder) :: tiles
        type(sparse_columns) :: structure
        integer :: position = 0
        integer(int64) :: sorted_groups(2)
    end type
contains
    subroutine begin_generation(output,index)
        type(angular_writer), intent(inout) :: output
        integer, intent(in) :: index
        call output%begin_block(index,csf_count,packed_block_symmetries(index), &
            active_csf_cutoffs(index))
    end subroutine

    logical function skip_pair(index,column,row)
        integer, intent(in) :: index,column,row
        skip_pair = use_first_order_restriction .and. row > active_csf_cutoffs(index) .and. row /= column
    end function

    ! Generate scalar T(ab) before Coulomb V^k(abcd) in the source CSF order.
    subroutine generate_column(work,output,column,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer, intent(in) :: column
        integer(int64), intent(inout) :: generated(31:)
        integer :: row,previous,orbital_a,orbital_b
        real(real64) :: scalar(max_orbitals)
        associate(tiles=>work%tiles,structure=>work%structure,position=>work%position)
            if (writing_order) call order_event(output%block,column,0,[0],0.0_real64)
            do row = 1, column
                if (skip_pair(output%block,column,row)) cycle
                previous = position
                if (row == column) call reserve_position(structure,output%block,column,row,position)
                if (row /= column) call scalar_pair(column,row,orbital_a,orbital_b,scalar)
                ! A rejected scalar pair defines only orbital_a.
                if (row /= column) then
                    if (orbital_a /= 0) call emit_scalar(tiles,structure,column,row,position,generated, &
                        orbital_a,orbital_b,scalar(1))
                end if
                call coulomb_pair(column,row)
                call emit_coulomb(tiles,structure,column,row,position,generated,previous)
                if (structure%pending == tiles%width) &
                    call tiles%flush(output%header,output%current,structure,output%stream,output%staging_path)
            end do
        end associate
    end subroutine

    subroutine report_generated(generated,rank)
        integer(int64), intent(in) :: generated(31:)
        integer, intent(in) :: rank
        integer :: multipole_rank
        if (use_first_order_restriction .and. rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) generated(31), " T coefficients generated;"
            do multipole_rank = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) generated(32+multipole_rank)," V(k=",multipole_rank, &
                    ") coefficients generated;"
            end do
        end if
    end subroutine

    subroutine finish_window(work,output,generated)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer(int64), intent(in) :: generated(31:)
        associate(tiles=>work%tiles,structure=>work%structure,position=>work%position)
            call structure%finish(position)
            call tiles%finish(output,structure)
            if (sum(generated)+tiles%retained/=output%current%contribution_count) &
                call fail_file_io("Window generation",0,"Incorrect contribution count",output%block)
            call structure%release()
        end associate
    end subroutine

    subroutine patch_block(work,output)
        type(angular_block), intent(inout) :: work
        type(angular_writer), intent(inout) :: output
        integer :: channel
        if (use_first_order_restriction .and. output%header%rank == 0) then
            associate(bounds=>output%current%channel_offsets)
                write(summary_output_unit,*) bounds(2)," I(ab) integrals;"
                do channel=32,32+max_coulomb_multipole_rank
                    write(summary_output_unit,*) "multipole_rank = ",channel-32,", distinct Slater integrals = ", &
                        bounds(channel-29)-bounds(channel-30)
                end do
            end associate
        end if
        work%sorted_groups(1)=output%current%channel_offsets(2)
        work%sorted_groups(2)=output%current%group_count-work%sorted_groups(1)
        call output%close_block()
    end subroutine
end module angular_generation
