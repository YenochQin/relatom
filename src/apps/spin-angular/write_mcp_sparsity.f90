module write_mcp_sparsity_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity
contains

    ! Convert scratch triples (column, row, cumulative position) to column ends and row indices.
    subroutine write_mcp_sparsity(write_sparsity_summary,nonzero_element_count,print_details,symmetry_block_index,mpi_rank, &
        & mpi_process_count,output_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_temporary_units
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use orbital_csf_basis, only: csf_count

        ! Procedure interfaces
        use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer :: mcp_append_unit
        procedure(write_mcp_sparsity_summary) :: write_sparsity_summary
        integer, intent(in) :: nonzero_element_count
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        logical  :: print_details
        character, intent(in) :: output_file_prefix*(*)
        integer :: stored_symmetry_block_index, previous_column_end, previous_column_index, sparse_entry_index, &
            & column_index, cumulative_nonzero_count, &
            & io_status, csf_column_index
        integer, pointer :: column_end_positions(:)
        integer, pointer :: row_indices(:)
        character :: mcp_record_signature*3

        if (mpi_rank == 0) write (output_unit, "(/,a)") &
            "Analysing sparse matrix array definition file"

        read (mcp_temporary_units(30)) mcp_record_signature, stored_symmetry_block_index
        if (symmetry_block_index /= stored_symmetry_block_index) then
            write (error_unit, *) "write_mcp_sparsity: symmetry_block_index = ", symmetry_block_index, &
                " differs from stored_symmetry_block_index = ", stored_symmetry_block_index
            stop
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
            read (mcp_temporary_units(30)) column_index, row_indices(sparse_entry_index), cumulative_nonzero_count
            if (column_index /= previous_column_index) then
                column_end_positions(previous_column_index) = previous_column_end
                previous_column_index = column_index
            end if
            previous_column_end = cumulative_nonzero_count
        end do
        column_end_positions(previous_column_index) = previous_column_end
        ! Append this block after the .30 header and interaction settings.
        open(newunit=mcp_append_unit, file=output_file_prefix//".30", status="OLD", form="UNFORMATTED", iostat=io_status&
            , position="APPEND")
        if (io_status /= 0) then
            write (error_unit, *) " Error when opening ", output_file_prefix//".30"
            stop
        end if

        write (mcp_append_unit) "MCP", symmetry_block_index, csf_count
        write (mcp_append_unit) nonzero_element_count
        write (mcp_append_unit) (column_end_positions(csf_column_index),csf_column_index=mpi_rank + 1,csf_count, &
            & mpi_process_count), &
            & (row_indices(sparse_entry_index),sparse_entry_index=1,nonzero_element_count)
        close(mcp_append_unit)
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
        return
    end subroutine write_mcp_sparsity
end module write_mcp_sparsity_interface
