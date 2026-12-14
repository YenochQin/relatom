! Open the MCP channels and handle the symmetry-block metadata used by the calculation.
module connect_mcp_files_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: connect_mcp_files
contains

    ! Channel 30 records the sparse Hamiltonian structure and symmetry-block metadata.
    ! Channel 31 stores one-electron T coefficients. Channels 32 and above store V(k).
    ! Each channel records the generating rank, process count, basis size, and interaction settings.
    subroutine connect_mcp_files(core_subshell_count, input_symmetry_block_count, block_labels, file_prefix)
        ! Module dependencies
        use mcp_file_metadata, only: mcp_input_units
        use input_error_handling, only: fail_input_io
        use serial_mcp_header, only: read_serial_mcp_header
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        use mcp_file_metadata, only: max_mcp_file_multipole_rank
        use rmcdhf_mcp_options, only: mcp_diagonal_only, mcp_first_order_perturbation
        use serial_mpi_context, only: mpi_process_count, mpi_rank
        use, intrinsic :: iso_fortran_env, only: error_unit
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use integer_format, only: format_integer
        implicit none (type, external)

        ! Arguments
        integer  :: core_subshell_count
        integer , intent(in) :: input_symmetry_block_count
        character , intent(in) :: file_prefix*(*)
        character  :: block_labels(*)*8

        ! Local declarations
        integer :: storage_status
        integer :: sparse_input_unit
        integer :: file_prefix_length, io_status, read_status, symmetry_block_index, mcp_channel, text_length
        logical :: all_channels_exist, channel_file_exists
        character :: channel_number_text*2
        character(len=len(file_prefix)+3) :: file_path

        file_prefix_length = len_trim(file_prefix)

        file_path = file_prefix(1:file_prefix_length)//".30"
        sparse_input_unit = -1
        open(newunit=sparse_input_unit, file=file_path, form="UNFORMATTED", status="OLD", iostat=io_status, &
            position="asis", &
            action="read")
        if (io_status /= 0) call fail_input_io(io_status, sparse_input_unit, "spin-angular input open "//trim(file_path))

        ! Check each record before using its contents.

        read (sparse_input_unit, iostat=read_status) core_subshell_count, symmetry_block_count, max_mcp_file_multipole_rank
        if (read_status /= 0) call fail_input_io(read_status, sparse_input_unit, "spin-angular input global header")
        if (max_mcp_file_multipole_rank < 0 .or. max_mcp_file_multipole_rank > 67) &
            call fail_input_io(0, sparse_input_unit, "spin-angular input invalid multipole rank for two-digit channels")
        if (symmetry_block_count>input_symmetry_block_count .or. symmetry_block_count<1) then
            write (error_unit, "(a,i0)") "connect_mcp_files: symmetry_block_count = ", symmetry_block_count
            call fail_input_io(0, sparse_input_unit, "spin-angular input invalid block count")
        end if

        allocate(csf_counts_by_block(0:symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "connect_mcp_files: cannot allocate csf_counts_by_block"
        csf_counts_by_block(0) = 0

        read (sparse_input_unit, iostat=read_status) (csf_counts_by_block(symmetry_block_index),symmetry_block_index=1, &
            & symmetry_block_count)
        if (read_status /= 0) call fail_input_io(read_status, sparse_input_unit, "spin-angular input block sizes")
        read (sparse_input_unit, iostat=read_status) (block_labels(symmetry_block_index),symmetry_block_index=1, &
            & symmetry_block_count)
        if (read_status /= 0) call fail_input_io(read_status, sparse_input_unit, "spin-angular input block labels")

        ! Look for other mcp files

        all_channels_exist = .true.
        do mcp_channel = 31, 32 + max_mcp_file_multipole_rank
            call format_integer (mcp_channel, channel_number_text, text_length)
            file_path = file_prefix(1:file_prefix_length)//"."//channel_number_text(1:2)
            inquire(file=file_path, exist=channel_file_exists)
            all_channels_exist = all_channels_exist .and. channel_file_exists
        end do

        if (.not.all_channels_exist) then
            write (error_unit, *) "The mcp files do not exist"
            call fail_input_io(0, sparse_input_unit, "spin-angular input missing channel file")
        end if

        ! Open the files; check file headers

        allocate(mcp_input_units(30:32 + max_mcp_file_multipole_rank))
        mcp_input_units = -1
        mcp_input_units(30) = sparse_input_unit

        do mcp_channel = 30, 32 + max_mcp_file_multipole_rank

            if (mcp_channel /= 30) then
                call format_integer (mcp_channel, channel_number_text, text_length)
                file_path = file_prefix(1:file_prefix_length)//"."//channel_number_text(1:2)
                open (newunit=mcp_input_units(mcp_channel), file=file_path, form="unformatted", status="old", &
                    position="rewind", action="read", iostat=io_status)
                if (io_status /= 0) call fail_input_io(io_status, -1, &
                    "spin-angular input open "//trim(file_path))
            end if

            call read_serial_mcp_header(mcp_input_units(mcp_channel), mcp_channel, symmetry_block_count, mpi_rank, &
                & mpi_process_count)
            read (mcp_input_units(mcp_channel), iostat=read_status) mcp_diagonal_only, first_order_csf_cutoff, &
                & mcp_first_order_perturbation
            if (read_status /= 0) call fail_input_io(read_status, mcp_input_units(mcp_channel), "spin-angular input channel flags")

        end do

        return
    end subroutine connect_mcp_files
end module connect_mcp_files_interface
