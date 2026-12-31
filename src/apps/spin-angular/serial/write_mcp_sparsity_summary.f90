module write_mcp_sparsity_summary_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity_summary
contains

    subroutine write_mcp_sparsity_summary(nonzero_element_count, csf_count, block)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: int64
        use terminal_output, only: report_block_sparsity
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: nonzero_element_count
        integer, intent(in) :: csf_count, block

        call report_block_sparsity(block, int(nonzero_element_count,int64), csf_count)
    end subroutine write_mcp_sparsity_summary
end module write_mcp_sparsity_summary_interface
