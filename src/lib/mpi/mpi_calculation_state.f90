! Read calculation choices on rank zero and broadcast them to the remaining ranks.
module mpi_calculation_state
    use mpi_io_errors, only: check_mpi_status
    ! Module dependencies
    use calculation_state_files, only: read_state_name, read_state_pair, read_state_settings
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: mpi_rank, mpi_bcast, mpi_character, mpi_logical, mpi_comm_world
    implicit none (type, external)

    ! Module interface
    private
    public :: read_mpi_state_name, read_mpi_state_pair, read_mpi_state_settings
contains
    ! Validate the state name on rank zero before broadcasting the full fixed-length field.
    subroutine read_mpi_state_name(name)
        ! Arguments
        character(*), intent(out) :: name

        ! Local declarations
        integer :: state_input_status
        integer :: mpi_return_code
        if (mpi_rank == 0) then
            call read_state_name(name, status=state_input_status)
            if (state_input_status /= 0) call abort_input_mpi()
        end if
        call mpi_bcast(name, len(name), mpi_character, 0, mpi_comm_world, mpi_return_code)
        call check_mpi_status(mpi_return_code,"bcast name")
    end subroutine

    ! Validate both names before broadcasting the pair in input order.
    subroutine read_mpi_state_pair(names)
        ! Arguments
        character(*), intent(out) :: names(2)

        ! Local declarations
        integer :: state_input_status
        integer :: mpi_return_code
        if (mpi_rank == 0) then
            call read_state_pair(names(1), names(2), status=state_input_status)
            if (state_input_status /= 0) call abort_input_mpi()
        end if
        call mpi_bcast(names, size(names)*len(names), mpi_character, 0, mpi_comm_world, mpi_return_code)
        call check_mpi_status(mpi_return_code,"bcast names")
    end subroutine

    subroutine read_mpi_state_settings(question, answer)
        ! Arguments
        character(*), intent(in) :: question
        logical, intent(out) :: answer

        ! Local declarations
        integer :: mpi_return_code
        if (mpi_rank == 0) call read_state_settings(question, answer, abort_input_mpi)
        call mpi_bcast(answer, 1, mpi_logical, 0, mpi_comm_world, mpi_return_code)
        call check_mpi_status(mpi_return_code,"bcast answer")
    end subroutine
end module mpi_calculation_state
