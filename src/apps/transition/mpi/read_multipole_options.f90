module read_multipole_options_interface
    use mpi_io_errors, only: check_mpi_status
    use transition_multipoles, only: max_requests, read_requests, set_requests
    implicit none (type, external)
    private
    public :: read_multipole_options
contains
    subroutine read_multipole_options()
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_rank
        use mpi_io_errors, only: abort_input_mpi
        integer :: codes(max_requests), restrictions(max_requests), n

        if (mpi_rank == 0) call read_requests(codes,restrictions,n,abort_input_mpi)
        call mpi_bcast(n,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast n")
        call mpi_bcast(codes,n,mpi_integer,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast codes")
        call mpi_bcast(restrictions,n,mpi_integer,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast restrictions")
        call set_requests(codes(:n),restrictions(:n))
    end subroutine read_multipole_options
end module read_multipole_options_interface
