module connect_mcp_files_interface
    use angular_solver_input, only: angular_input, install_angular_metadata
    implicit none (type, external)
    private
    public :: connect_mcp_files
contains
    subroutine connect_mcp_files(core, maximum_blocks, labels, path)
        integer, intent(out) :: core
        integer, intent(in) :: maximum_blocks
        character(8), intent(out) :: labels(maximum_blocks)
        character(*), intent(in) :: path
        call angular_input%open(path,0,1,maximum_blocks)
        call install_angular_metadata(core,labels)
    end subroutine
end module connect_mcp_files_interface
