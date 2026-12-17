module write_mcp_sparsity_interface
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity
contains

    ! Convert scratch triples (column, row, cumulative position) to column ends and row indices.
    subroutine write_mcp_sparsity(write_sparsity_summary,nonzero_element_count,print_details,symmetry_block_index,mpi_rank, &
        & mpi_process_count,indexed_output,reuse)
        ! Module dependencies
        use native_lbl_reuse, only: reuse_source
        use mpi_indexed_mcp, only: indexed_mcp, write_indexed_sparse, read_indexed_sparse
        use mcp_generation_options, only: mcp_temporary_units
        use rangular_profile, only: stage_clock, record_stage
        use, intrinsic :: iso_fortran_env, only: int64, output_unit, error_unit
        use orbital_csf_basis, only: csf_count

        ! Procedure interfaces
        use write_mcp_sparsity_summary_mpi_interface, only: write_mcp_sparsity_summary_mpi
        implicit none (type, external)
        integer :: record_status
        character(512) :: record_message
        integer :: storage_status

        ! Arguments and local declarations
        type(indexed_mcp), intent(inout) :: indexed_output
        type(reuse_source), intent(in) :: reuse
        integer :: prefix_size, retained_rows
        procedure(write_mcp_sparsity_summary_mpi) :: write_sparsity_summary
        integer, intent(in) :: nonzero_element_count
        integer , intent(in) :: symmetry_block_index
        integer , intent(in) :: mpi_rank
        integer , intent(in) :: mpi_process_count
        logical  :: print_details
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
            call fail_file_io("Temporary MCP channel", 0, "Block mismatch", symmetry_block_index)
        end if
        allocate(column_end_positions(0:csf_count), stat=storage_status)
        if (storage_status /= 0) error stop "write_mcp_sparsity: cannot allocate column_end_positions"
        allocate(row_indices(nonzero_element_count), stat=storage_status)
        if (storage_status /= 0) error stop "write_mcp_sparsity: cannot allocate row_indices"

        previous_column_end = 0
        previous_column_index = 0
        retained_rows = 0
        if (reuse%block > 0) then
            prefix_size = int(reuse%shard%block_sizes(reuse%block))
            retained_rows = int(reuse%shard%row_counts(reuse%block))
            call read_indexed_sparse(reuse%shard,reuse%block, &
                column_end_positions(mpi_rank+1:prefix_size:mpi_process_count),row_indices(:retained_rows))
        end if
        do sparse_entry_index = retained_rows + 1, nonzero_element_count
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
        ! An empty rank leaves the previous column at zero and contributes empty slices.
        column_end_positions(previous_column_index) = previous_column_end
        call record_stage("sparsity_scratch_readback", symmetry_block_index, read_start_count, &
            int(nonzero_element_count,int64), storage="disk")
        write_start_count = stage_clock()
        ! Serialize cumulative ends only for this rank's cyclically owned columns.
        call write_indexed_sparse(indexed_output,symmetry_block_index, &
            column_end_positions(mpi_rank+1:csf_count:mpi_process_count),row_indices)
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
end module write_mcp_sparsity_interface
