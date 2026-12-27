! Optimize radial orbitals and CSF mixing coefficients with a serial MCDHF calculation.
program rmcdhf_main
    use scf_snapshot, only: snapshot_session,sha256
    use calculation_file_units, only: summary_output_unit
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use solver_dimensions, only: davidson_options, read_davidson_options
    use block_level_selection, only: report_symmetry_blocks
    use run_report, only: terminal_report
    use scf_report, only: report_input, report_output
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use scf_policy, only: read_orthogonalization_order, resolve_default_phase
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_file_units, only: calculation_log_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use scf_policy, only: choice_length, policy_defaults, read_scf_settings, record_scf_settings
    use serial_mpi_context, only: mpi_process_count, mpi_rank
    use calculation_state_files, only: check_orbital_output, named_angular_output
    use calculation_state_files, only: state_files, state_name_length, files_for_state, read_state_name
    use calculation_state_files, only: serial_angular_path
    use program_banners, only: mcdhf_banner, mcdhf_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use solver_profile, only: open_solver_profile, close_solver_profile, solver_now, record_solver_stage

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use rmcdhf_summary_file, only: open_summary_file
    use angular_solver_input, only: angular_input
    use angular_verification, only: open_verification, close_verification
    use potential_index_profile, only: open_potential_profile,close_potential_profile
    use connect_mcp_files_interface, only: connect_mcp_files
    use load_csf_basis_data_interface, only: load_csf_basis_data
    use read_scf_options_interface, only: read_scf_options
    use rmcdhf_input_summary, only: write_input_summary
    use open_mixing_output_interface, only: open_mixing_output

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use run_scf_iterations_interface, only: run_scf_iterations

    ! Module dependencies
    implicit none (type, external)
    type(snapshot_session) :: snapshots
    type(terminal_report) :: report
    type(davidson_options) :: options
    integer :: argument_index, argument_status, basename_start
    character(len=512) :: argument_text, timings_filename
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer :: closed_core_subshell_count, core_subshell_count
    integer(int64) :: start_clock_count
    real(real64) :: preload_started
    type(state_files) :: calculation_files
    character(state_name_length+1) :: state_name
    logical :: extended_optimal_level, use_default_settings, sort_by_error
    character(choice_length) :: choices(size(policy_defaults))
    character :: block_labels(maximum_input_symmetry_blocks)*8
    logical :: verify_requested
    verify_requested = .false.
    timings_filename = ""
    argument_index = 1
    do while (argument_index <= command_argument_count())
        call get_command_argument(argument_index, argument_text)
        select case (trim(argument_text))
        case ("--timings")
            if (len_trim(timings_filename) > 0) error stop "Duplicate --timings option"
            if (argument_index + 1 > command_argument_count()) error stop "Missing --timings filename"
            call get_command_argument(argument_index + 1, timings_filename, status=argument_status)
            if (argument_status /= 0 .or. len_trim(timings_filename) == 0) error stop "Invalid --timings filename"
            argument_index = argument_index + 2
        case ("--spin-angular-verify")
            if (verify_requested) error stop "Duplicate --spin-angular-verify"
            verify_requested = .true.
            argument_index = argument_index+1
        case ("--help")
            write (output_unit, "(A)") "mcdhf [--timings NEW_FILE.csv] [--spin-angular-verify]"
            stop
        case default
            error stop "Unknown mcdhf option; use --help"
        end select
    end do
    call begin_run_timer (start_clock_count, "RMCDHF", banner=mcdhf_banner, startup=mcdhf_startup)
    ! Use a single-process context for the serial kernels.
    mpi_rank = 0
    mpi_process_count = 1
    call read_davidson_options(options,report=.false.)

    call snapshots%configure()
    if (snapshots%replay/="".and.(verify_requested.or.timings_filename/="")) error stop "Read-only replay"
    call read_state_name(state_name)
    if (snapshots%capture/="".or.snapshots%replay/="") snapshots%shards = [sha256(serial_angular_path(state_name))]
    call read_scf_settings(use_default_settings,choices)
    calculation_files = files_for_state(state_name)
    if (len_trim(timings_filename) > 0) then
        basename_start = scan(timings_filename, "/"//achar(92), back=.true.) + 1
        associate(name => timings_filename(basename_start:))
            if (named_angular_output(trim(name)) .or. name == calculation_files%mixing .or. &
                name == calculation_files%orbitals .or. &
                name == calculation_files%scf_log .or. name == calculation_files%scf_summary .or. &
                name == calculation_files%scf_debug) error stop "Timings conflict with state output"
        end associate
        if (verify_requested .and. timings_filename(basename_start:) == trim(state_name)//".spin-angular.bits") &
            error stop "Timings conflict with verification output"
        call open_solver_profile(timings_filename)
        call open_potential_profile(trim(state_name)//".spin-angular","new")
    end if
    if (snapshots%replay=="") call check_orbital_output(calculation_files%orbitals, writing_initial=.false.)
    if (snapshots%replay/="") then
        if (.not.use_default_settings) error stop "SCF replay requires default input settings"
        open(newunit=calculation_log_unit,status="scratch",action="write")
        open(newunit=summary_output_unit,status="scratch",action="write")
    else
        call open_required_file(calculation_log_unit, calculation_files%scf_log, &
            action="write", status="unknown")
    end if
    write(calculation_log_unit,"(A)") trim(state_name)

    ! Record whether the run uses default SCF options.

    nondefault_options_flag = merge(0, 1, use_default_settings)
    call record_scf_settings(calculation_log_unit,use_default_settings,choices)

    ! Load the MCP metadata and the descriptor basis, then check that they agree.

    call configure_debug_output (calculation_files%scf_debug)
    call initialize_machine_constants
    call initialize_physical_constants

    if (snapshots%replay=="") call open_summary_file (calculation_files%scf_summary)

    call connect_mcp_files (closed_core_subshell_count, maximum_input_symmetry_blocks, block_labels, &
        serial_angular_path(state_name))
    call load_csf_basis_data (calculation_files%descriptors, closed_core_subshell_count, core_subshell_count, block_labels)
    if (closed_core_subshell_count /= core_subshell_count) error stop "RMCDHF: closed-core subshell count mismatch"

    ! Serial SCF consumes only the decoded in-memory dataset after this point.
    preload_started = solver_now()
    call angular_input%preload()
    call record_solver_stage("angular_preload",0,0,0,solver_now()-preload_started, &
        sum(angular_input%file%blocks%contribution_count), &
        angular_input%sparse_bytes+angular_input%directory_bytes+angular_input%payload_bytes,"input")

    if (mpi_rank == 0) then
        call report_symmetry_blocks(block_labels)
    end if

    ! Read the SCF controls and prepare the radial orbitals.

    call read_scf_options (extended_optimal_level, block_labels, nucleus_data_filename, &
        calculation_files%initial_orbitals, options)
    call resolve_default_phase(choices(6),extended_optimal_level,enforce_orbital_orthogonality)

    if (mpi_rank == 0) then
        call write_input_summary
        if (extended_optimal_level.and.snapshots%replay=="") call open_mixing_output (calculation_files%mixing)
    end if

    call initialize_log_factorial_table

    ! Iterate the SCF solution and save the optimized orbitals.

    call read_orthogonalization_order(use_default_settings,sort_by_error)
    call report_input(report, block_labels, state_name,calculation_files%descriptors,calculation_files%header, &
        calculation_files%initial_orbitals,serial_angular_path(state_name),options,extended_optimal_level,snapshots%replay/="")
    if (verify_requested) call open_verification(trim(state_name)//".spin-angular.bits","new")
    call run_scf_iterations (extended_optimal_level, calculation_files%orbitals, options,snapshots,sort_by_error)
    call close_output(calculation_log_unit, calculation_files%scf_log)
    if (snapshots%replay=="") then
        call report_output(report, snapshots%capture, &
            calculation_files%orbitals,calculation_files%mixing,calculation_files%scf_log, &
            calculation_files%scf_summary,extended_optimal_level)
        if (timings_filename/="") call report%output("Timings",timings_filename)
        if (verify_requested) call report%output("Verification",trim(state_name)//".spin-angular.bits")
    end if

    ! Report elapsed time.

    call close_verification()
    call close_potential_profile()
    call angular_input%close()
    call close_solver_profile()
    call finish_run_timer (start_clock_count)

    stop
end program rmcdhf_main
