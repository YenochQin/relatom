module write_mcp_sparsity_interface
    use input_error_handling, only: fail_file_io, close_output, open_required_file
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity, append_mc2_structure
contains

    ! Convert scratch triples (column, row, cumulative position) to column ends and row indices.
    subroutine write_mcp_sparsity(write_sparsity_summary,nonzero_element_count,print_details,symmetry_block_index,mpi_rank, &
        & mpi_process_count,output_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_temporary_units
        use rangular_profile, only: stage_clock, record_stage
        use, intrinsic :: iso_fortran_env, only: int64, output_unit, error_unit
        use orbital_csf_basis, only: csf_count

        ! Procedure interfaces
        use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer :: record_status
        character(512) :: record_message
        procedure(write_mcp_sparsity_summary) :: write_sparsity_summary
        integer, intent(in) :: nonzero_element_count
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        logical  :: print_details
        character, intent(in) :: output_file_prefix*(*)
        integer :: stored_symmetry_block_index, previous_column_end, previous_column_index, sparse_entry_index, &
            & column_index, cumulative_nonzero_count
        integer(int64) :: read_start_count, write_start_count
        integer, pointer :: column_end_positions(:)
        integer, pointer :: row_indices(:)
        character :: mcp_record_signature*3

        read_start_count = stage_clock()
        if (mpi_rank == 0) write (output_unit, "(/,a)") &
            "Analysing sparse matrix array definition file"

        read(mcp_temporary_units(30), iostat=record_status, iomsg=record_message) mcp_record_signature, stored_symmetry_block_index
        if (record_status /= 0) &
            call fail_file_io("Reading temporary MCP channel", record_status, record_message, symmetry_block_index)
        if (symmetry_block_index /= stored_symmetry_block_index) then
            write (error_unit, *) "write_mcp_sparsity: symmetry_block_index = ", symmetry_block_index, &
                " differs from stored_symmetry_block_index = ", stored_symmetry_block_index
            error stop 1
        end if
        allocate(column_end_positions(0:csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "write_mcp_sparsity: cannot allocate column_end_positions"
        if (nonzero_element_count < size(column_end_positions(mpi_rank+1::mpi_process_count))) &
            error stop "write_mcp_sparsity: missing diagonal entries"
        allocate(row_indices(nonzero_element_count), stat=storage_status)
        if (storage_status /= 0) error stop "write_mcp_sparsity: cannot allocate row_indices"

        column_end_positions = 0
        previous_column_end = 0
        previous_column_index = 0
        do sparse_entry_index = 1, nonzero_element_count
            read(mcp_temporary_units(30), iostat=record_status, iomsg=record_message) column_index, &
                row_indices(sparse_entry_index), cumulative_nonzero_count
            if (record_status /= 0) &
                call fail_file_io("Reading temporary MCP channel", record_status, record_message, symmetry_block_index)
            if (column_index /= previous_column_index) then
                column_end_positions(previous_column_index) = previous_column_end
                previous_column_index = column_index
            end if
            previous_column_end = cumulative_nonzero_count
        end do
        column_end_positions(previous_column_index) = previous_column_end
        call record_stage("sparsity_scratch_readback", symmetry_block_index, read_start_count, &
            int(nonzero_element_count,int64), storage="disk")
        write_start_count = stage_clock()
        call append_mc2_structure(output_file_prefix, symmetry_block_index, &
            column_end_positions(mpi_rank+1:csf_count:mpi_process_count), row_indices)
        if (associated(column_end_positions)) then
            deallocate(column_end_positions)
        else
            write(error_unit,'(a)') "write_mcp_sparsity: column_end_positions is not allocated"
        end if
        if (associated(row_indices)) then
            deallocate(row_indices)
        else
            write(error_unit,'(a)') "write_mcp_sparsity: row_indices is not allocated"
        end if
        call write_sparsity_summary(print_details, nonzero_element_count, csf_count, symmetry_block_index)
        call record_stage("sparsity_final_write", symmetry_block_index, write_start_count, &
            int(nonzero_element_count,int64), storage="disk")
        return
    end subroutine write_mcp_sparsity

    subroutine append_mc2_structure(output_file_prefix, symmetry_block_index, ends, rows)
        use orbital_csf_basis, only: csf_count
        character(*), intent(in) :: output_file_prefix
        integer, intent(in) :: symmetry_block_index, ends(:), rows(:)
        integer :: record_status, mcp_append_unit, nonzero_element_count
        character(512) :: record_message

        nonzero_element_count = size(rows)
        ! Append this block after the .30 header and interaction settings.
        call open_required_file(mcp_append_unit, output_file_prefix//".30", action="write", &
            status="old", form="unformatted", position="append")

        write(mcp_append_unit, iostat=record_status, iomsg=record_message) "MCP", symmetry_block_index, csf_count
        if (record_status /= 0) &
            call fail_file_io("Writing "//output_file_prefix//".30", record_status, record_message, symmetry_block_index)
        write(mcp_append_unit, iostat=record_status, iomsg=record_message) nonzero_element_count
        if (record_status /= 0) &
            call fail_file_io("Writing "//output_file_prefix//".30", record_status, record_message, symmetry_block_index)
        write(mcp_append_unit, iostat=record_status, iomsg=record_message) ends, rows
        if (record_status /= 0) &
            call fail_file_io("Writing "//output_file_prefix//".30", record_status, record_message, symmetry_block_index)
        call close_output(mcp_append_unit, output_file_prefix//".30")
    end subroutine append_mc2_structure
end module write_mcp_sparsity_interface
