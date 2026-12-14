! Open the spin-angular output channels and write their block and orbital metadata.
module open_mcp_outputs_interface
    use input_error_handling, only: fail_file_io, close_output
    implicit none (type, external)

    ! Module interface
    private
    public :: open_mcp_outputs
contains

    subroutine open_mcp_outputs(mpi_rank, mpi_process_count, core_subshell_count, block_labels, output_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_output_units
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: diagonal_only, max_coulomb_multipole_rank, use_first_order_restriction

        ! Procedure interfaces
        use connect_mcp_files_interface, only: connect_mcp_files
        use read_calculation_options_interface, only: read_calculation_options
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mpi_rank
        integer  :: mpi_process_count
        integer  :: core_subshell_count
        character  :: output_file_prefix*(*)
        character  :: block_labels(*)*8

        ! Local declarations
        integer :: record_status
        character(512) :: record_message
        integer :: mcp_channel_index

        call connect_mcp_files (mpi_rank, mpi_process_count, core_subshell_count, block_labels, output_file_prefix)

        if (mpi_rank == 0) call read_calculation_options

        ! Record the interaction flags and first block cutoff in each channel header.
        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            write(mcp_output_units(mcp_channel_index), iostat=record_status, iomsg=record_message) diagonal_only, &
                active_csf_cutoffs(1), use_first_order_restriction
            if (record_status /= 0) &
                call fail_file_io("Writing "//trim(output_file_prefix), record_status, record_message)
        end do

        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            call close_output(mcp_output_units(mcp_channel_index), output_file_prefix)
        end do

        return
    end subroutine open_mcp_outputs
end module open_mcp_outputs_interface
