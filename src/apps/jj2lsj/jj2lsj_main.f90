! Load the jj-coupled basis and run the LSJ conversion for the selected states.
! When both relativistic partners occupy a shell, list j = l - 1/2 before j = l + 1/2.
! The LS basis follows the same shell order.
! The LS–jj coefficient tables are in the ls_jj_coefficients modules.
!
! Original jj2lsj copyright (c) 2025 G. Gaigalas and Ch. F. Fischer.
program jj2lsj_main
    ! Module dependencies
    use terminal_output, only: startup_rule
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use jj2lsj_profile, only: profile_finish, profile_start
    use jj2lsj_conversion, only: run_ls_coupling_conversion
    use log_factorial_table, only: initialize_log_factorial_table
    use nucleus_data_input, only: read_nucleus_data
    use program_banners, only: jj2lsj_banner, jj2lsj_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use physical_constants, only: initialize_physical_constants
    implicit none (type, external)
    integer(int64) :: start_clock_count
    call begin_run_timer (start_clock_count, "jj2lsj_omp", banner=jj2lsj_banner, defer_rule=.true., startup=jj2lsj_startup)
    call profile_start()
    write (output_unit, "(A)") &
        "", &
        "  Labels: name.mcdhf.lsj.labels or name.ci.lsj.labels", &
        "  Optional reports use the same name.mcdhf.lsj or name.ci.lsj stem:", &
        "    .csf-list, .expansion, .unique-labels, .unique-labels.summary, .profile.csv", &
        "  Optional transformation cache for input or output: name.lsj.transform.cache", &
        ""
    write (output_unit, "(a)") startup_rule
    ! Initialize the log-factorial table for angular algebra.
    call initialize_physical_constants
    call initialize_log_factorial_table
    call read_nucleus_data(nucleus_data_filename)
    call run_ls_coupling_conversion
    call profile_finish()
    call finish_run_timer (start_clock_count)
    stop
end program jj2lsj_main
