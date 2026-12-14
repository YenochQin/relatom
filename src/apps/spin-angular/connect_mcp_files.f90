! Open the spin-angular channels and handle the symmetry-block metadata used by the calculation.
module connect_mcp_files_interface
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: connect_mcp_files
contains

    ! Create sequential channels .30 for structure, .31 for T, and .(32+k) for V^k.
    subroutine connect_mcp_files(mpi_rank, mpi_process_count, core_subshell_count, block_labels, output_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_output_units, mcp_temporary_units
        use mcp_generation_options, only: max_coulomb_multipole_rank
        use orbital_csf_basis, only: orbital_count, orbital_two_j
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use, intrinsic :: iso_fortran_env, only: error_unit
        use integer_format, only: format_integer
        use serial_mcp_header, only: write_serial_mcp_header
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        integer, intent(in) :: core_subshell_count
        character, intent(in) :: output_file_prefix*(*)
        character, intent(in) :: block_labels(*)*8

        ! Local declarations
        integer :: record_status
        character(512) :: record_message
        integer :: mcp_channel_index, prefix_length, text_length, open_status, symmetry_block_index
        integer :: orbital_index, opened_channel_index
        character :: number_text*2
        ! Allocate V channels for ranks zero through the largest orbital 2j, inclusive.
        max_coulomb_multipole_rank = 0
        do orbital_index = 1, orbital_count
            max_coulomb_multipole_rank = max(max_coulomb_multipole_rank,orbital_two_j(orbital_index))
        end do

        ! Replace the active sequential coefficient channels.

        allocate(mcp_output_units(30:32 + max_coulomb_multipole_rank))
        allocate(mcp_temporary_units(30:32 + max_coulomb_multipole_rank))
        prefix_length = len_trim(output_file_prefix)
        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            call format_integer (mcp_channel_index, number_text, text_length)
            open(newunit=mcp_output_units(mcp_channel_index), file=output_file_prefix(1:prefix_length)//"."// &
                & number_text(1:2), form="unformatted", &
                status="replace", iostat=open_status, &
                action="write")
            if (open_status == 0) cycle
            do opened_channel_index = 30, mcp_channel_index - 1
                close(mcp_output_units(opened_channel_index))
            end do
            write (error_unit, *) "Cannot write ", output_file_prefix(1:prefix_length)//"."//number_text(1:2), &
                & ", iostat=", open_status
            error stop 1
        end do
        ! The .30 metadata precedes the MC2 basis header shared by all channels.
        write(mcp_output_units(30), iostat=record_status, iomsg=record_message) core_subshell_count, symmetry_block_count, &
            max_coulomb_multipole_rank
        if (record_status /= 0) &
            call fail_file_io("Writing "//trim(output_file_prefix)//".30", record_status, record_message)
        write(mcp_output_units(30), iostat=record_status, iomsg=record_message) (csf_counts_by_block(symmetry_block_index), &
            symmetry_block_index=1,symmetry_block_count)
        if (record_status /= 0) &
            call fail_file_io("Writing "//trim(output_file_prefix)//".30", record_status, record_message)
        write(mcp_output_units(30), iostat=record_status, iomsg=record_message) (block_labels(symmetry_block_index), &
            symmetry_block_index=1,symmetry_block_count)
        if (record_status /= 0) &
            call fail_file_io("Writing "//trim(output_file_prefix)//".30", record_status, record_message)

        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            call write_serial_mcp_header(mcp_output_units(mcp_channel_index), mcp_channel_index, symmetry_block_count, &
                & mpi_rank, mpi_process_count)
        end do

        return
    end subroutine connect_mcp_files
end module connect_mcp_files_interface
