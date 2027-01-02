! Provide the serial counterparts of the radial-density parallel operations.
module density_parallel
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use csf_basis_loader, only: load_density_basis => load_angular_csf_basis
    use nucleus_data_input, only: read_nucleus_data
    use run_timer, only: begin_run_timer, finish_run_timer
    use program_banners, only: radial_density_startup
    implicit none (type, external)

    ! Module state
    character(*), parameter :: radial_density_program_name = "radial-density"
    integer :: mpi_rank = 0, mpi_process_count = 1
    integer(int64), private :: start_clock_count
contains
    subroutine verify_relativity()
        ! No other ranks to compare in a serial calculation.
    end subroutine

    subroutine parallel_start
        use application_config, only: load_config
        call load_config("radial-density")
        call begin_run_timer (start_clock_count, radial_density_program_name, startup=radial_density_startup)
    end subroutine parallel_start

    subroutine parallel_finish
        call finish_run_timer (start_clock_count)
    end subroutine parallel_finish

    subroutine collect_density(local, total)
        real(real64), allocatable, intent(inout) :: local(:,:,:)
        real(real64), allocatable, intent(out) :: total(:,:,:)

        call move_alloc(local, total)
    end subroutine collect_density

    subroutine density_abort()
        error stop 1
    end subroutine density_abort

    subroutine density_fail(message, stage)
        use run_report, only: terminal_report, report_for_rank, stage_density
        character(*), intent(in) :: message
        character(*), optional, intent(in) :: stage
        type(terminal_report) :: report
        character(:), allocatable :: context

        context = stage_density
        if (present(stage)) context = stage
        report = report_for_rank(mpi_rank, mpi_process_count)
        call report%error(context, radial_density_program_name//": "//message, local=.true.)
        error stop 1
    end subroutine density_fail
end module density_parallel
