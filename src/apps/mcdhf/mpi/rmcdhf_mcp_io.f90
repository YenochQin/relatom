module rmcdhf_mcp_io
    use application_config, only: cfg_int
    use angular_solver_input, only: angular_input
    implicit none (type,external)
    private
    public :: read_mcp_options, close_mcp_input
    integer, protected, public :: read_batch_records = 65536
contains
    subroutine read_mcp_options()
        read_batch_records=cfg_int("spin_angular_read_batch",65536)
    end subroutine

    subroutine close_mcp_input()
        call angular_input%close()
    end subroutine
end module rmcdhf_mcp_io
