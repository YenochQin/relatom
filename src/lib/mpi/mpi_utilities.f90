module mpi_utilities
    ! Module dependencies
    use mpi_runtime, only: initialize_mpi_runtime, finalize_mpi_runtime
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_mpi_runtime
    public :: start_mpi_application
    public :: show_mpi_help_and_stop
    public :: initialize_mpi_runtime_with_status
    public :: finish_mpi_application
    public :: finalize_mpi_runtime
    public :: allreduce_mpi_real_sum
    public :: reduce_mpi_real_sum_to_root
    public :: reduce_mpi_real_max_to_root
    public :: allreduce_mpi_integer_sum
contains

    ! Command-line help needs a rank, but no timer, input files or work directories.
    subroutine show_mpi_help_and_stop(lines)
        use, intrinsic :: iso_fortran_env, only: output_unit
        use mpi_f08, only: mpi_finalize, mpi_success
        use mpi_state, only: mpi_rank, mpi_process_count, processor_name, processor_name_length
        implicit none (type, external)

        character(*), intent(in) :: lines(:)
        integer :: line_index, mpi_return_code

        call initialize_mpi_runtime(mpi_rank, mpi_process_count, processor_name, processor_name_length)
        if (mpi_rank == 0) then
            do line_index = 1, size(lines)
                write (output_unit, "(a)") trim(lines(line_index))
            end do
            flush (output_unit)
        end if
        call mpi_finalize(mpi_return_code)
        if (mpi_return_code /= mpi_success) error stop "MPI_Finalize failed"
        stop
    end subroutine show_mpi_help_and_stop

    ! Start MPI in the caller's directory. Rank zero reports inputs and outputs, and workers can silence stdout.
    subroutine start_mpi_application (rank, process_count, processor_name, processor_name_length, start_ticks, &
        program_name, description, input_file_description, &
        output_file_description, quiet_workers, banner, startup)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit, int64, output_unit
        use mpi_run_logging, only: report_mpi_rank_values
        use program_banners, only: startup_description
        use terminal_output, only: write_line, startup_rule
        use run_timer, only: begin_run_timer

        implicit none (type, external)

        ! Arguments
        integer, intent(out) :: rank, process_count, processor_name_length
        integer(int64), intent(out) :: start_ticks
        character(len=*), intent(out) :: processor_name
        character(len=*), intent(in) :: program_name, description
        character(len=*), intent(in) :: input_file_description, output_file_description
        logical, intent(in) :: quiet_workers
        character(len=*), optional, intent(in) :: banner(:)
        type(startup_description), optional, intent(in) :: startup

        ! Local declarations
        integer :: output_open_status
        character(len=256) :: output_message

        call initialize_mpi_runtime (rank, process_count, processor_name, processor_name_length)
        start_ticks = 0_int64
        if (rank == 0) call begin_run_timer (start_ticks, program_name, banner=banner, startup=startup, defer_rule=.true.)

        if (rank == 0) then
            if (.not. present(startup)) then
                call write_line(output_unit, description)
                call write_line(output_unit, " Input files:  "//input_file_description)
            end if
            call write_line(output_unit, " Output files: "//output_file_description)
        else if (quiet_workers) then
            ! Reconnect the worker's normal output stream.
            open (unit=output_unit, file="/dev/null", status="OLD", action="WRITE", &
                iostat=output_open_status, iomsg=output_message)
            ! A failed redirect is a warning. The worker continues to participate in collectives.
            if (output_open_status /= 0) then
                write(error_unit,"(a,i0,a,i0,2a)") "MPI worker output warning: rank=", &
                    rank, "; iostat=", output_open_status, "; ", trim(output_message)
            end if
        end if

        call report_mpi_rank_values (rank, process_count, "Participating nodes:", processor_name, as_hosts=.true.)
        if (rank == 0) write (output_unit, "(a)") startup_rule
    end subroutine start_mpi_application

    ! Start MPI and configure per-rank work paths. Rank zero reports host and path groups.
    subroutine initialize_mpi_runtime_with_status (rank, process_count, processor_name, processor_name_length, start_ticks, &
        startup_directory, serial_io_directory, rank_scratch_root, program_name, banner, startup, input_files)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: int64, output_unit
        use mpi_run_logging, only: report_mpi_rank_values
        use program_banners, only: startup_description
        use terminal_output, only: write_line, startup_rule
        use run_timer, only: begin_run_timer
        use mpi_work_paths, only: prepare_mpi_work_directories

        implicit none (type, external)

        ! Arguments
        integer, intent(out)  :: rank,  process_count, processor_name_length
        integer(int64), intent(out) :: start_ticks
        character(len=*), intent(out) :: processor_name
        character(len=*), intent(in) :: program_name
        character(len=*), intent(out) :: startup_directory, serial_io_directory, rank_scratch_root
        character(len=*), optional, intent(in) :: banner(:)
        type(startup_description), optional, intent(in) :: startup
        character(len=*), optional, intent(in) :: input_files(:)

        call initialize_mpi_runtime (rank, process_count, processor_name, processor_name_length)
        start_ticks = 0_int64
        if (rank == 0) call begin_run_timer (start_ticks, program_name, banner=banner, startup=startup, &
            input_files=input_files, defer_rule=.true.)
        call report_mpi_rank_values (rank, process_count, "Participating nodes:", processor_name, as_hosts=.true.)

        ! Keep the serial I/O directory for rank 0 and select a scratch root for each rank.
        call prepare_mpi_work_directories (startup_directory, serial_io_directory, rank_scratch_root)

        call report_mpi_rank_values (rank, process_count, "Start Dir:", startup_directory, as_hosts=.false.)
        if (rank == 0) then
            call write_line(output_unit, "Serial I/O Dir (rank 0): "//serial_io_directory)
        end if
        call report_mpi_rank_values (rank, process_count, "Work Dir (Parallel I/O):", rank_scratch_root, as_hosts=.false.)
        if (rank == 0) write (output_unit, "(a)") startup_rule
    end subroutine initialize_mpi_runtime_with_status

    ! All ranks finalize MPI before rank 0 reports the end of the run.
    subroutine finish_mpi_application (rank, start_ticks)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: int64, output_unit
        use mpi_f08, only: mpi_finalize, mpi_success
        use run_timer, only: finish_run_timer
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: rank
        integer(int64), intent(in) :: start_ticks

        ! Local declarations
        integer :: mpi_return_code

        flush (output_unit)
        call mpi_finalize (mpi_return_code)
        if (mpi_return_code /= mpi_success) error stop "MPI_Finalize failed"
        if (rank == 0) call finish_run_timer (start_ticks)

        return
    end subroutine finish_mpi_application

    ! Sum real values element by element and return the result on every rank.
    subroutine allreduce_mpi_real_sum (values, value_count)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_f08, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_sum
        use blas_lapack_interfaces, only: dcopy
        implicit none (type, external)

        ! Arguments
        integer, intent(in)                         :: value_count
        real(real64), intent(inout) ::   values(1:value_count)

        ! Local declarations
        integer                                     :: mpi_return_code
        real(real64)                :: summed_values(1:value_count)

        summed_values = 0.0_real64
        call mpi_allreduce (values, summed_values, value_count, mpi_double_precision, &
            mpi_sum, mpi_comm_world, mpi_return_code)
        call dcopy (value_count, summed_values, 1, values, 1)

        return
    end subroutine allreduce_mpi_real_sum

    ! Sum real values element by element and replace the values on rank zero.
    subroutine reduce_mpi_real_sum_to_root (values, value_count)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_state, only: mpi_rank
        use mpi_f08, only: mpi_comm_world, mpi_double_precision, mpi_reduce, mpi_sum
        use blas_lapack_interfaces, only: dcopy
        implicit none (type, external)

        ! Arguments
        integer, intent(in)                          :: value_count
        real(real64), intent(inout) :: values(1:value_count)

        ! Local declarations
        integer                                      :: mpi_return_code
        real(real64)                 :: summed_values(1:value_count)

        if (mpi_rank == 0) then
            summed_values = 0.0_real64
            call mpi_reduce (values, summed_values, value_count, mpi_double_precision, mpi_sum, 0, &
                mpi_comm_world, mpi_return_code)
            call dcopy (value_count, summed_values, 1, values, 1)
        else
            call mpi_reduce (values, summed_values, value_count, mpi_double_precision, mpi_sum, 0, &
                mpi_comm_world, mpi_return_code)
        end if

        return
    end subroutine reduce_mpi_real_sum_to_root

    ! Reduce real values by element-wise maximum and replace the values on rank zero.
    subroutine reduce_mpi_real_max_to_root (values, value_count)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_state, only: mpi_rank
        use mpi_f08, only: mpi_comm_world, mpi_double_precision, mpi_max, mpi_reduce
        use blas_lapack_interfaces, only: dcopy
        implicit none (type, external)

        ! Arguments
        integer, intent(in)                          :: value_count
        real(real64), intent(inout) :: values(1:value_count)

        ! Local declarations
        integer                                      :: mpi_return_code
        real(real64)                 :: maximum_values(1:value_count)

        if (mpi_rank == 0) then
            call mpi_reduce (values, maximum_values, value_count, mpi_double_precision, mpi_max, 0, &
                mpi_comm_world, mpi_return_code)
            call dcopy (value_count, maximum_values, 1, values, 1)
        else
            call mpi_reduce (values, maximum_values, value_count, mpi_double_precision, mpi_max, 0, &
                mpi_comm_world, mpi_return_code)
        end if

        return
    end subroutine reduce_mpi_real_max_to_root

    ! Sum integer values element by element and return the result on every rank.
    subroutine allreduce_mpi_integer_sum (values, value_count)
        ! Module dependencies
        use mpi_f08, only: mpi_allreduce, mpi_comm_world, mpi_integer, mpi_sum
        implicit none (type, external)

        ! Arguments
        integer, intent(in)                         :: value_count
        integer, intent(inout) ::  values(1:value_count)

        ! Local declarations
        integer                                     :: mpi_return_code
        integer                ::  summed_values(1:value_count)

        summed_values = 0

        call mpi_allreduce (values, summed_values, value_count, mpi_integer, mpi_sum, &
            mpi_comm_world, mpi_return_code)
        values = summed_values

        return
    end subroutine allreduce_mpi_integer_sum
end module mpi_utilities
