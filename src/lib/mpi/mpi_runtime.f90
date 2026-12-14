module mpi_runtime
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_mpi_runtime
    public :: finalize_mpi_runtime
contains
    ! Initialize MPI_COMM_WORLD and return the rank, process count and processor name.
    subroutine initialize_mpi_runtime (rank, process_count, processor_name, processor_name_length)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use input_error_handling, only: register_file_abort
        use mpi_io_errors, only: abort_input_mpi
        use mpi_f08, only: mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_get_processor_name, mpi_init, mpi_success
#ifdef GRASP_OPENMPI_OSC_SM
        use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
#endif
        implicit none (type, external)

        ! Arguments
        integer, intent(out)  :: rank,  process_count, processor_name_length
        character(len=*), intent(out) :: processor_name

        ! Local declarations
        integer :: mpi_return_code

#ifdef GRASP_OPENMPI_OSC_SM
        interface
            function setenv(name, value, overwrite) bind(C, name="setenv") result(status)
                import :: c_char, c_int
                implicit none (type, external)
                character(kind=c_char), intent(in) :: name(*), value(*)
                integer(c_int), value :: overwrite
                integer(c_int) :: status
            end function setenv
        end interface

        ! Open MPI reads MCA settings during initialization. Keep an explicit launcher override.
        if (setenv(c_char_"OMPI_MCA_osc"//c_null_char, c_char_"sm"//c_null_char, 0_c_int) /= 0_c_int) &
            error stop "Cannot set the Open MPI OSC default"
#endif
        call mpi_init (mpi_return_code)
        call mpi_comm_rank (mpi_comm_world, rank, mpi_return_code)
        call register_file_abort(abort_input_mpi, rank)
        call mpi_comm_size (mpi_comm_world, process_count, mpi_return_code)
        call mpi_get_processor_name (processor_name, processor_name_length, mpi_return_code)
        if (mpi_return_code /= mpi_success) &
            write (error_unit, *)  "MPI processor name query failed: mpi_return_code = ", mpi_return_code, " rank = ", rank

        return
    end subroutine initialize_mpi_runtime
    ! Collective shutdown with a diagnostic from each calling rank. All ranks must reach the barrier.
    subroutine finalize_mpi_runtime (message, rank)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use mpi_f08, only: mpi_barrier, mpi_comm_world, mpi_finalize
        implicit none (type, external)

        ! Arguments
        integer, intent(in)  ::  rank
        character(len=*), intent(in) :: message

        ! Local declarations
        integer :: mpi_return_code

        write (error_unit, *)  "mpi stopped by node-", rank, " from ", message
        call mpi_barrier (mpi_comm_world,mpi_return_code)
        call mpi_finalize (mpi_return_code)

        stop
    end subroutine finalize_mpi_runtime
end module mpi_runtime
