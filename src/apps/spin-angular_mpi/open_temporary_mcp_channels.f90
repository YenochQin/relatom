module open_temporary_mcp_channels_interface
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: open_temporary_mcp_channels
contains

    subroutine open_temporary_mcp_channels(symmetry_block_index, max_coulomb_multipole_rank, temporary_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_temporary_units
        use integer_format, only: format_integer
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: symmetry_block_index
        integer , intent(in) :: max_coulomb_multipole_rank
        character , intent(in) :: temporary_file_prefix*(*)

        ! Local declarations
        integer :: record_status
        character(512) :: record_message
        integer :: mcp_channel_index, text_length, open_status, opened_channel_index, prefix_length
        character(256) :: open_message
        character :: channel_number_text*2
        ! Scratch files use sequential unformatted records, starting with the block identifier.
        prefix_length = len_trim(temporary_file_prefix)
        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            call format_integer (mcp_channel_index, channel_number_text, text_length)
            open (newunit=mcp_temporary_units(mcp_channel_index), &
                file=temporary_file_prefix(1:prefix_length)//"."//channel_number_text(1:2), &
                form="unformatted", status="unknown", position="rewind", iostat=open_status, iomsg=open_message, &
                action="readwrite")
            if (open_status == 0) cycle
            do opened_channel_index = 30, mcp_channel_index - 1
                close(mcp_temporary_units(opened_channel_index))
            end do
            call fail_file_io("Opening temporary MCP "//trim(temporary_file_prefix), &
                open_status, open_message, symmetry_block_index)
        end do

        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            write(mcp_temporary_units(mcp_channel_index), iostat=record_status, iomsg=record_message) "MCP", symmetry_block_index
            if (record_status /= 0) &
                call fail_file_io("Writing temporary MCP channel", record_status, record_message, symmetry_block_index)
        end do

        return
    end subroutine open_temporary_mcp_channels
end module open_temporary_mcp_channels_interface
