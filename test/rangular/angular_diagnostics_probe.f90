! Synthetic scratch and trace records only. This probe needs no atomic inputs.
program angular_diagnostics_probe
    use iso_fortran_env, only: int64, real64
    use angular_record_trace, only: open_angular_record_trace, close_angular_record_trace, &
        write_angular_record_block, write_angular_record
    use angular_pair_operations, only: reserve_position, timing
    use angular_columns, only: sparse_columns
    use rangular_profile, only: open_stage_profile, close_stage_profile
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)

    type(sparse_columns) :: structure
    integer :: position, block_index
    character(512) :: records_path, timing_path

    call get_command_argument(1, records_path)
    call get_command_argument(2, timing_path)
    call structure%initialize(1,0,1,2,3)
    position = 0
    call reserve_position(structure,1,1,1,position)
    if (timing%staging%calls /= 0) error stop "disabled counter"
    call open_stage_profile(timing_path, .true.)
    call reserve_position(structure,1,2,1,position)
    if (timing%staging%calls /= 1) error stop "staging counter"
    if (position /= 2 .or. any(structure%rows(:2) /= [1,1])) error stop "sparse positions"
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
contains
    ! Historical LBL columns store only the packed label. Reconstruct a canonical
    ! orbital combination so the independent verifier can encode the same label.
    subroutine write_angular_record_from_label(block_index, column_csf, row_csf, channel, packed_label, &
        & coefficient)
        use grasp_parameters, only: orbital_index_radix
        ! Arguments
        integer, intent(in) :: block_index, column_csf, row_csf, channel
        integer(int64), intent(in) :: packed_label
        real(real64), intent(in) :: coefficient

        ! Local declarations
        integer(int64) :: pair_high, pair_low, radix_squared
        integer :: orbital_a, orbital_b, orbital_c, orbital_d, multipole_rank
        orbital_c = 0
        orbital_d = 0
        multipole_rank = 0
        if (channel == 31) then
            orbital_b = int(packed_label / orbital_index_radix)
            orbital_a = int(mod(packed_label, int(orbital_index_radix, int64)))
        else
            multipole_rank = channel - 32
            radix_squared = int(orbital_index_radix, int64)*int(orbital_index_radix, int64)
            pair_low = packed_label / radix_squared
            pair_high = mod(packed_label, radix_squared)
            orbital_a = int(pair_low / orbital_index_radix)
            orbital_c = int(mod(pair_low, int(orbital_index_radix, int64)))
            orbital_b = int(pair_high / orbital_index_radix)
            orbital_d = int(mod(pair_high, int(orbital_index_radix, int64)))
        end if
        call write_angular_record(block_index, column_csf, row_csf, channel, orbital_a, orbital_b, &
            & orbital_c, orbital_d, multipole_rank, coefficient)
    end subroutine write_angular_record_from_label

end program angular_diagnostics_probe
