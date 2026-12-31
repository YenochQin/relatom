module mpi_mcp_calculation_input
    use mpi_angular_shards, only: angular_shard_path, open_angular_shards
    use angular_solver_input, only: angular_input, install_angular_metadata
    implicit none (type, external)
    private
    public :: open_calculation_mcp, open_angular_shards, angular_shard_path
contains
    subroutine open_calculation_mcp(core,maximum_blocks,labels,path)
        integer, intent(out) :: core
        integer, intent(in) :: maximum_blocks
        character(8), intent(out) :: labels(maximum_blocks)
        character(*), intent(in) :: path
        call open_angular_shards(angular_input,path,maximum_blocks)
        call install_angular_metadata(core,labels)
    end subroutine
end module mpi_mcp_calculation_input
