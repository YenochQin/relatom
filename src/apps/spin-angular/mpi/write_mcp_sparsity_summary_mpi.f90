module write_mcp_sparsity_summary_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity_summary_mpi
contains

    subroutine write_mcp_sparsity_summary_mpi(print_details, nonzero_element_count, csf_count, block)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, int64, error_unit
        use terminal_output, only: report_block_sparsity
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_f08, only: mpi_success
        use mpi_state, only: mpi_comm_world, mpi_error_code, mpi_integer8, mpi_rank, mpi_reduce, mpi_sum
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: nonzero_element_count
        integer, intent(in) :: csf_count, block
        logical, intent(in) :: print_details

        ! Local constants
        character(len=*), parameter :: routine_name ="write_mcp_sparsity_summary_mpi"

        ! Local declarations
        integer(int64) :: global_nonzero_count, rank_nonzero_count

        rank_nonzero_count = int(nonzero_element_count,int64)
        call mpi_reduce (rank_nonzero_count, global_nonzero_count, 1, mpi_integer8, mpi_sum, 0,  &
            mpi_comm_world, mpi_error_code)
        if (mpi_error_code /= mpi_success) call fail_input_io_mpi(mpi_error_code,-1,"Reduce sparse count")
        if (mpi_rank == 0) then
            if (global_nonzero_count < csf_count .or. global_nonzero_count > csf_count*(csf_count+1_int64)/2) &
                call fail_input_io_mpi(0,-1,"Invalid global sparse count")
            call report_block_sparsity(block, global_nonzero_count, csf_count)
            flush (output_unit)
        end if

        if (print_details) then
            if (mpi_rank == 0) then
                call ensure_debug_output()
                write (angular_debug_unit, *)
                call ensure_debug_output()
                write (angular_debug_unit, *) "From ", routine_name, " :"
                call ensure_debug_output()
                write (angular_debug_unit, '(" Number of nonzero elements in H(DC): ",i0)') global_nonzero_count
                write (error_unit, *) "This part not finished. See ", routine_name
                call ensure_debug_output()
                write (angular_debug_unit, *) "This part not finished. See ", routine_name
            end if
        end if
        return
    end subroutine write_mcp_sparsity_summary_mpi
end module write_mcp_sparsity_summary_mpi_interface
