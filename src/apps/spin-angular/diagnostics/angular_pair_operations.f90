! Only the diagnostic target wraps the pair operations.
module angular_pair_operations
    use iso_fortran_env, only: int64, real64
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use grasp_parameters, only: max_orbitals
    use angular_record_trace, only: angular_record_trace_active, write_angular_record
    use rangular_profile, only: stage_clock, detailed_stage_timing, pair_loop_profile
    use angular_pair_kernels, only: store => emit_term, reserve => reserve_position, &
        scalar => scalar_pair, coulomb => coulomb_pair
    implicit none (type, external)
    private
    public :: emit_term, reserve_position, scalar_pair, coulomb_pair
    type(pair_loop_profile), public :: timing
contains
    subroutine scalar_pair(column,row,a,b,coefficients)
        integer, intent(in) :: column,row
        integer, intent(out) :: a,b
        real(real64), intent(out) :: coefficients(max_orbitals)
        integer(int64) :: started
        if (detailed_stage_timing) started=stage_clock()
        call scalar(column,row,a,b,coefficients)
        if (detailed_stage_timing) call timing%one_electron%add(started)
    end subroutine

    subroutine coulomb_pair(column,row)
        integer, intent(in) :: column,row
        integer(int64) :: started
        if (detailed_stage_timing) started=stage_clock()
        call coulomb(column,row)
        if (detailed_stage_timing) call timing%two_electron%add(started)
    end subroutine

    subroutine reserve_position(structure,block_index,column,row,position)
        type(sparse_columns), intent(inout) :: structure
        integer, intent(in) :: block_index,column,row
        integer, intent(inout) :: position
        integer(int64) :: started
        if (detailed_stage_timing) started=stage_clock()
        call reserve(structure,block_index,column,row,position)
        if (detailed_stage_timing) call timing%staging%add(started)
    end subroutine

    subroutine emit_term(tiles,structure,column,row,position,counts,channel,a,b,c,d,value)
        type(window_builder), intent(inout) :: tiles
        type(sparse_columns), intent(in) :: structure
        integer, intent(in) :: column,row,position,channel,a,b,c,d
        integer(int64), intent(inout) :: counts(31:)
        real(real64), intent(in) :: value
        integer(int64) :: started
        if (angular_record_trace_active) call write_angular_record(tiles%block,column,row,channel,a,b,c,d,max(0,channel-32),value)
        if (detailed_stage_timing) started=stage_clock()
        call store(tiles,structure,column,row,position,counts,channel,a,b,c,d,value)
        if (detailed_stage_timing) call timing%staging%add(started)
    end subroutine
end module angular_pair_operations
