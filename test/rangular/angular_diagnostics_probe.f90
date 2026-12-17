! Synthetic scratch and trace records only. This probe needs no atomic inputs.
program angular_diagnostics_probe
    use iso_fortran_env, only: int64, real64
    use angular_record_trace, only: open_angular_record_trace, close_angular_record_trace, &
        write_angular_record_block, write_angular_record, write_angular_record_from_label
    use angular_scratch, only: write_sparse_position
    use mcp_generation_options, only: mcp_temporary_units
    use rangular_profile, only: pair_loop_profile, open_stage_profile, close_stage_profile
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)

    type(pair_loop_profile) :: timing
    integer :: unit, fields(3), block_index
    character(512) :: records_path, timing_path

    call get_command_argument(1, records_path)
    call get_command_argument(2, timing_path)
    allocate(mcp_temporary_units(30:30))
    open(newunit=unit, status="scratch", form="unformatted", action="readwrite")
    mcp_temporary_units(30) = unit
    call write_sparse_position(1, 1, 1, 1, timing%staging)
    if (timing%staging%calls /= 0) error stop "disabled counter"
    call open_stage_profile(timing_path, .true.)
    call write_sparse_position(1, 2, 1, 2, timing%staging)
    if (timing%staging%calls /= 1) error stop "staging counter"
    rewind(unit)
    read(unit) fields
    if (any(fields /= [1, 1, 1])) error stop "first position"
    read(unit) fields
    if (any(fields /= [2, 1, 2])) error stop "second position"
    close(unit)
    call timing%report(1, include_cache=.true.)
    call close_stage_profile()

    call open_angular_record_trace(records_path)
    do block_index = 1, 2
        call write_angular_record_block(block_index, 2, 0, 1, 2, orbital_index_radix, 0_int64, 0_int64)
        call write_angular_record(block_index, 2, 1, 31, 1, 2, 0, 0, 0, 0.5_real64)
        call write_angular_record_from_label(block_index, 2, 1, 31, orbital_index_radix+2_int64, -0.0_real64)
        call write_angular_record(block_index, 2, 2, 33, 1, 2, 1, 2, 1, 0.25_real64)
    end do
    call close_angular_record_trace()
end program angular_diagnostics_probe
