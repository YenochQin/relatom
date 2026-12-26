! Optimize orbitals with the MPI MCDHF solver using rank-local MCP files.
program rmcdhf_mpi_main
    use scf_snapshot, only: snapshot_session,sha256
    use calculation_file_units, only: summary_output_unit
    use input_error_handling, only: close_output
    use input_error_handling, only: open_required_file
    ! Module dependencies
    use solver_dimensions, only: davidson_options
    use mpi_davidson, only: read_mpi_davidson_options
    use grasp_parameters, only: max_path_length
    use block_level_selection, only: report_symmetry_blocks
    use run_report, only: terminal_report
    use scf_report, only: report_input, report_output
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use scf_policy, only: read_orthogonalization_order, resolve_default_phase
    use, intrinsic :: iso_fortran_env, only: int64
    use nucleus_data_format, only: nucleus_data_filename
    use rmcdhf_mcp_io, only: read_mcp_options, start_mcp_logs, close_mcp_input, logging_enabled, verification_enabled
    use mpi_mcp_calculation_input, only: angular_shard_path
    use calculation_file_units, only: calculation_log_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use scf_policy, only: choice_length, policy_defaults, read_scf_settings, record_scf_settings, configure_scf_policy
    use mpi_f08, only: mpi_allgather
    use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_logical, mpi_character, mpi_success
    use mpi_io_errors, only: abort_input_mpi
    use closed_core_subshells, only: closed_core_subshell_count
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_state_files, only: check_orbital_output
    use calculation_state_files, only: state_files, state_name_length, files_for_state
    use mpi_calculation_state, only: read_mpi_state_name

    ! Procedure interfaces
    use configure_debug_output_mpi_interface, only: configure_debug_output_mpi

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use rmcdhf_summary_file, only: open_summary_file
    use connect_mcp_files_interface, only: connect_mcp_files
    use load_csf_basis_data_mpi_interface, only: load_csf_basis_data_mpi
    use read_scf_options_mpi_interface, only: read_scf_options_mpi
    use rmcdhf_input_summary, only: write_input_summary
    use open_mixing_output_interface, only: open_mixing_output

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use run_scf_iterations_mpi_interface, only: run_scf_iterations_mpi

    ! Module dependencies
    use program_banners, only: mcdhf_banner, mcdhf_mpi_startup
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application
    implicit none (type, external)
    type(snapshot_session) :: snapshots
    type(terminal_report) :: report
    type(davidson_options) :: options
    integer, parameter :: maximum_input_symmetry_blocks = 50
    integer :: core_subshell_count, serial_io_directory_length
    integer(int64) :: start_clock_count
    type(state_files) :: calculation_files
    character(state_name_length+1) :: state_name
    logical :: extended_optimal_level, use_default_settings, sort_by_error
    character(choice_length) :: choices(size(policy_defaults))
    integer :: policy_status
    character :: block_labels(maximum_input_symmetry_blocks)*8
    character(max_path_length) :: startup_directory, serial_io_directory, rank_scratch_root
    character(:), allocatable :: csf_descriptor_path, nucleus_file_path, initial_radial_file_path
    character(:), allocatable :: mixing_output_path, radial_output_path, angular_path

    ! Initialize MPI and set up the I/O and scratch directories.
    startup_directory = "  "
    csf_descriptor_path = "  "
    serial_io_directory = "  "
    nucleus_file_path = "  "
    rank_scratch_root = "  "
    initial_radial_file_path = "  "
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,       &
        startup_directory, serial_io_directory, rank_scratch_root, "RMCDHF_MPI", banner=mcdhf_banner, &
            startup=mcdhf_mpi_startup)
    snapshots%parallel = .true.
    if (mpi_rank==0) call snapshots%configure()
    call mpi_bcast(snapshots%capture,max_path_length,mpi_character,0,mpi_comm_world,policy_status)
    if (policy_status/=mpi_success) call abort_input_mpi()
    call mpi_bcast(snapshots%replay,max_path_length,mpi_character,0,mpi_comm_world,policy_status)
    if (policy_status/=mpi_success) call abort_input_mpi()
    call mpi_bcast(snapshots%assess,1,mpi_logical,0,mpi_comm_world,policy_status)
    if (policy_status/=mpi_success) call abort_input_mpi()
    call mpi_bcast(snapshots%reverse,1,mpi_logical,0,mpi_comm_world,policy_status)
    if (policy_status/=mpi_success) call abort_input_mpi()
    call read_mpi_davidson_options(options,report=.false.)
    call read_mcp_options(read_only=snapshots%replay/="")
    serial_io_directory_length = len_trim (serial_io_directory)

    ! Record whether the run uses default SCF options.

    call read_mpi_state_name(state_name)
    if (mpi_rank == 0) call read_scf_settings(use_default_settings,choices,abort_input_mpi)
    call mpi_bcast(use_default_settings,1,mpi_logical,0,mpi_comm_world,policy_status)
    if (policy_status /= mpi_success) call abort_input_mpi()
    call mpi_bcast(choices,size(choices)*choice_length,mpi_character,0,mpi_comm_world,policy_status)
    if (policy_status /= mpi_success) call abort_input_mpi()
    if (mpi_rank /= 0) then
        call configure_scf_policy(choices,policy_status)
        if (policy_status /= 0) call abort_input_mpi()
    end if
    calculation_files = files_for_state(state_name)
    if (mpi_rank == 0.and.snapshots%replay=="") &
        call check_orbital_output(trim(serial_io_directory)//"/"//calculation_files%orbitals,writing_initial=.false.)
    nondefault_options_flag = merge(0, 1, use_default_settings)
    if (mpi_rank == 0) then
        if (snapshots%replay/="") then
            if (.not.use_default_settings) error stop "SCF replay requires default input settings"
            open(newunit=calculation_log_unit,status="scratch",action="write")
            open(newunit=summary_output_unit,status="scratch",action="write")
        else
            call open_required_file(calculation_log_unit, trim(startup_directory)//"/"//calculation_files%scf_log, &
                action="write", status="unknown")
        end if
        write(calculation_log_unit,"(A)") trim(state_name)
        call record_scf_settings(calculation_log_unit,use_default_settings,choices)
    end if

    ! Load the MCP metadata and the descriptor basis, then check that they agree.
    call configure_debug_output_mpi (trim(serial_io_directory)//"/"//calculation_files%scf_debug)
    call initialize_machine_constants
    call initialize_physical_constants

    if (mpi_rank == 0.and.snapshots%replay=="") &
        call open_summary_file (trim(serial_io_directory)//"/"//calculation_files%scf_summary)

    angular_path = angular_shard_path(startup_directory, rank_scratch_root)
    if (snapshots%capture/="".or.snapshots%replay/="") then
        allocate(snapshots%shards(mpi_process_count))
        call mpi_allgather(sha256(angular_path),64,mpi_character,snapshots%shards,64,mpi_character,mpi_comm_world,policy_status)
        if (policy_status/=mpi_success) call abort_input_mpi()
    end if
    call connect_mcp_files (closed_core_subshell_count, maximum_input_symmetry_blocks, block_labels, &
        angular_path)
    if(mpi_rank == 0) csf_descriptor_path = trim(serial_io_directory)//"/"//calculation_files%descriptors
    call load_csf_basis_data_mpi (csf_descriptor_path, core_subshell_count, block_labels)
    if (closed_core_subshell_count /= core_subshell_count) error stop "rmcdhf_mpi_main: closed-core subshell count mismatch"

    if (mpi_rank == 0) then
        call report_symmetry_blocks(block_labels)
    end if

    ! Read the SCF controls and prepare the radial orbitals.

    if(mpi_rank == 0) nucleus_file_path = serial_io_directory(1:serial_io_directory_length) // "/"//nucleus_data_filename
    if(mpi_rank == 0) initial_radial_file_path = trim(serial_io_directory)//"/"//calculation_files%initial_orbitals
    call read_scf_options_mpi (extended_optimal_level, block_labels, nucleus_file_path, &
        initial_radial_file_path, options)
    call resolve_default_phase(choices(6),extended_optimal_level,enforce_orbital_orthogonality)
    mixing_output_path = "  "
    if(mpi_rank == 0) mixing_output_path = trim(serial_io_directory)//"/"//calculation_files%mixing
    if (mpi_rank == 0) then
        call write_input_summary
        if (extended_optimal_level.and.snapshots%replay=="") call open_mixing_output (mixing_output_path)
    end if

    call initialize_log_factorial_table

    ! Iterate the SCF solution and save the optimized orbitals.

    radial_output_path = "  "
    if(mpi_rank == 0) radial_output_path = trim(serial_io_directory)//"/"//calculation_files%orbitals

    if (snapshots%replay=="") call start_mcp_logs(trim(state_name)//".spin-angular")
    if (mpi_rank==0) then
        call read_orthogonalization_order(use_default_settings,sort_by_error,abort_input_mpi)
        call report_input(report, block_labels, state_name, csf_descriptor_path, &
            trim(serial_io_directory)//"/"//calculation_files%header, &
            initial_radial_file_path,angular_path,options,extended_optimal_level,snapshots%replay/="")
    end if
    call mpi_bcast(sort_by_error,1,mpi_logical,0,mpi_comm_world,policy_status)
    if (policy_status/=mpi_success) call abort_input_mpi()
    call run_scf_iterations_mpi (extended_optimal_level, radial_output_path, options,snapshots,sort_by_error)
    if (mpi_rank == 0.and.snapshots%replay=="") then
        call report_output(report, snapshots%capture, &
            radial_output_path,mixing_output_path,trim(startup_directory)//"/"//calculation_files%scf_log, &
            trim(serial_io_directory)//"/"//calculation_files%scf_summary,extended_optimal_level)
        if (logging_enabled) &
            call report%output("Angular trace","<scratch>/<rank>/"//trim(state_name)//".spin-angular.io.csv")
        if (verification_enabled) &
            call report%output("Verification","<scratch>/<rank>/"//trim(state_name)//".spin-angular.bits")
    end if
    call close_mcp_input()

    ! Report elapsed time.

    if (mpi_rank == 0) call close_output(calculation_log_unit, calculation_files%scf_log)
    call finish_mpi_application (mpi_rank, start_clock_count)

end program rmcdhf_mpi_main
