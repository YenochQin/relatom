module mpi_application_config
    use application_config, only: read_config_packet, install_config, cfg_text, config_error, record_config, report_config
    use mpi_io_errors, only: abort_input_mpi, check_mpi_status
    use mpi_f08, only: mpi_bcast, mpi_integer, mpi_character, mpi_comm_world, mpi_finalize, mpi_comm_rank
    implicit none (type, external)
    private
    public :: load_mpi_config
contains
    subroutine load_mpi_config(app)
        character(*), intent(in) :: app
        integer :: rank, status, header(3)
        character(:), allocatable :: bytes
        logical :: check

        call mpi_comm_rank(mpi_comm_world,rank,status)
        call check_mpi_status(status,"config rank")
        header = 0
        if (rank==0) then
            call read_config_packet(app,.true.,bytes,header(1),check)
            if (allocated(bytes)) header(2) = len(bytes)
            header(3) = merge(1,0,check)
        end if
        call mpi_bcast(header,3,mpi_integer,0,mpi_comm_world,status)
        call check_mpi_status(status,"config status")
        if (header(1)/=0) then
            call mpi_finalize(status)
            error stop 2, quiet=.true.
        end if
        if (header(2)==0) then
            call mpi_finalize(status)
            stop 0, quiet=.true.
        end if
        if (rank/=0) allocate(character(header(2)) :: bytes)
        call mpi_bcast(bytes,len(bytes),mpi_character,0,mpi_comm_world,status)
        call check_mpi_status(status,"config fields")
        call install_config(app,bytes,abort_input_mpi)
        ! A prebuilt reader from before the migration can accept the file but omit the root.
        if (len(cfg_text("mpi_tmp"))==0) call config_error("mpi_tmp","missing from MPI packet, update libcsf_descriptor.a")
        call record_config("mpi_tmp",cfg_text("mpi_tmp"))
        if (header(3)/=0) then
            if (rank==0) call report_config()
            if (rank==0) write(*,'(a)') "Valid "//app//" configuration for conf="//cfg_text("conf")
            call mpi_finalize(status)
            stop 0, quiet=.true.
        end if
    end subroutine
end module mpi_application_config
