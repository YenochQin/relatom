module write_mcp_sparsity_summary_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity_summary
contains

    subroutine write_mcp_sparsity_summary(print_details, nonzero_element_count, csf_count, block)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: int64, error_unit
        use terminal_output, only: report_block_sparsity
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: nonzero_element_count
        integer, intent(in) :: csf_count, block
        logical, intent(in) :: print_details

        ! Local constants
        character(len=*), parameter :: routine_name ="write_mcp_sparsity_summary"

        call report_block_sparsity(block, int(nonzero_element_count,int64), csf_count)

        if (print_details) then
            call ensure_debug_output()
            write (angular_debug_unit, *)
            call ensure_debug_output()
            write (angular_debug_unit, *) "From ", routine_name, " :"
            call ensure_debug_output()
            write (angular_debug_unit, '(" Number of nonzero elements in H(DC): ",1i4)') nonzero_element_count

            write (error_unit, *) "This part not finished. See ", routine_name
            call ensure_debug_output()
            write (angular_debug_unit, *) "This part not finished. See ", routine_name
        end if

        return
    end subroutine write_mcp_sparsity_summary
end module write_mcp_sparsity_summary_interface
