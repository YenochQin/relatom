! Optional pre-sort emission witness for angular-coefficient verification.
! Records contain raw pair-loop fields only; positions and labels are
! reconstructed independently by scripts/verify_angular_records.py.
module angular_record_trace
    use input_error_handling, only: fail_file_io
    use iso_fortran_env, only: int64, real64, error_unit
    implicit none (type, external)

    ! Module interface
    private
    public :: angular_record_trace_active, open_angular_record_trace, close_angular_record_trace, &
        write_angular_record_block, write_angular_record, write_angular_record_from_label

    ! Module state
    logical :: angular_record_trace_active = .false.
    integer, save :: trace_unit = -1
    integer :: previous_column, previous_row, intra_pair_ordinal
    character(len=*), parameter :: header_line = &
        "block,column_csf,row_csf,channel,orbital_a,orbital_b,orbital_c,orbital_d,"// &
        "multipole_rank,intra_pair_ordinal,coefficient_bits"

contains

    subroutine open_angular_record_trace(filename)
        ! Arguments
        character(len=*), intent(in) :: filename

        ! Local declarations
        integer :: open_status
        if (len_trim(filename) == 0) return
        if (angular_record_trace_active) error stop "Angular presort record trace is already open"
        open(newunit=trace_unit, file=filename, status="new", action="write", form="formatted", iostat=open_status)
        if (open_status /= 0) then
            write(error_unit, '(a,i0,2a)') "Cannot create angular presort record trace (file must not exist), iostat=", &
                open_status, ": ", trim(filename)
            error stop 1
        end if
        angular_record_trace_active = .true.
        write(trace_unit, '(a)') "# angular-presort-records v1"
        write(trace_unit, '(a)') header_line
    end subroutine open_angular_record_trace

    subroutine close_angular_record_trace()
        ! Local declarations
        integer :: close_status
        if (.not. angular_record_trace_active) return
        close(trace_unit, iostat=close_status)
        angular_record_trace_active = .false.
        trace_unit = -1
        if (close_status /= 0) call fail_file_io("Closing angular presort record trace", close_status, &
            "Angular presort record trace close failed")
    end subroutine close_angular_record_trace

    subroutine write_angular_record_block(block_index, csf_count, rank_index, rank_count, orbital_count, &
        & orbital_radix, retained_columns, initial_position)
        ! Arguments
        integer, intent(in) :: block_index, csf_count, rank_index, rank_count, orbital_count, orbital_radix
        integer(int64), intent(in) :: retained_columns, initial_position
        if (.not. angular_record_trace_active) return
        previous_column = 0
        previous_row = 0
        intra_pair_ordinal = 0
        write(trace_unit, '(a,i0,8(a,i0))') "# block=", block_index, " csf_count=", csf_count, &
            " rank=", rank_index, " rank_count=", rank_count, " orbital_count=", orbital_count, &
            " orbital_radix=", orbital_radix, " retained_columns=", retained_columns, &
            " initial_position=", initial_position
    end subroutine write_angular_record_block

    subroutine write_angular_record(block_index, column_csf, row_csf, channel, orbital_a, orbital_b, &
        & orbital_c, orbital_d, multipole_rank, coefficient)
        ! Arguments
        integer, intent(in) :: block_index, column_csf, row_csf, channel, orbital_a, orbital_b, orbital_c, orbital_d, &
            multipole_rank
        real(real64), intent(in) :: coefficient

        ! Local declarations
        integer :: record_status
        character(512) :: record_message
        integer(int64) :: coefficient_bits
        if (.not. angular_record_trace_active) return
        if (column_csf /= previous_column .or. row_csf /= previous_row) then
            previous_column = column_csf
            previous_row = row_csf
            intra_pair_ordinal = 0
        end if
        intra_pair_ordinal = intra_pair_ordinal + 1
        coefficient_bits = transfer(coefficient, 0_int64)
        write(trace_unit, '(6(I0,","),4(I0,","),Z16.16)', iostat=record_status, iomsg=record_message) &
            block_index, column_csf, row_csf, channel, orbital_a, orbital_b, orbital_c, orbital_d, multipole_rank, &
            intra_pair_ordinal, coefficient_bits
        if (record_status /= 0) call fail_file_io("Writing angular presort record", record_status, record_message, &
            block_index)
    end subroutine write_angular_record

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
        if (.not. angular_record_trace_active) return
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

end module angular_record_trace
