! Exercise the terminal contract without reading a state or creating scientific files.
program run_report_probe
    use, intrinsic :: iso_fortran_env, only: int64
    use program_banners, only: nucleus_startup
    use run_report, only: terminal_report, stage_configurations, stage_checks, stage_output
#ifdef REPORT_MPI
    use run_report, only: report_for_rank
    use mpi_state, only: mpi_rank, mpi_process_count, processor_name, processor_name_length
    use mpi_utilities, only: start_mpi_application, finish_mpi_application
#else
    use run_timer, only: begin_run_timer, finish_run_timer
#endif
    implicit none (type, external)

    type(terminal_report) :: report
    integer(int64) :: ticks
    character(16) :: mode
    character(:), allocatable :: optional_path
    character(*), parameter :: path = "folder with spaces/"//repeat("轨道/", 18)//repeat("x", 120)//".wfn"

    call get_command_argument(1, mode)
#ifdef REPORT_MPI
    call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, ticks, &
        "probe", "", "", "optional", mode == "quiet", startup=nucleus_startup)
    report = report_for_rank(mpi_rank, mpi_process_count)
#else
    call begin_run_timer(ticks, "probe", startup=nucleus_startup)
#endif
    call report%stage(stage_configurations)
    call report%field("State", "sample")
    call report%field("轨道", path)
    call report%field("123456789012345678", "v")
    call report%field("Label over 18 columns", "continued")
    call report%stage(stage_checks)
    call report%warning(stage_checks, "shared warning")
    if (mode == "fail") then
        call report%error(stage_output, "cannot publish "//path)
        stop 7, quiet=.true.
    end if
    call report%field("Checked", "yes")
    call report%result("")
    if (mode /= "empty" .and. mode /= "export") then
        call report%result("  First row")
        call report%result(repeat("r", 100))
    end if
    call report%output("Skipped", "not-written.csv", written=.false.)
    call report%output("Absent", "")
    if (mode == "export") optional_path = "table.txt"
    call report%output("Export", optional_path)
    if (mode == "files") then
        call report%output("Orbitals", path)
        call report%output("Verification", "<rank>/verify.bits", written=.true.)
    end if
#ifdef REPORT_MPI
    call report%local_line("private progress")
    call report%error(stage_checks, "shared error")
    call report%warning(stage_checks, "private warning", local=.true.)
    call report%error(stage_checks, "private error "//repeat("z", 120), local=.true.)
    call finish_mpi_application(mpi_rank, ticks)
#else
    call finish_run_timer(ticks)
#endif
end program
