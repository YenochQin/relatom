program rmcdhf_main
    use scf_job, only: job
    use scf_input, only: begin_job,open_basis,read_options,finish_job,open_summary_file,open_mixing_output
    use run_scf_iterations_interface, only: run_scf_iterations
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use angular_solver_input, only: angular_input
    use scf_snapshot, only: snapshot_session,sha256
    use scf_detail, only: select_detail,report_snapshots
    use calculation_file_units, only: summary_output_unit
    use configure_debug_output_interface, only: configure_debug_output
    use application_config, only: cfg_text,cfg_flag
    use calculation_state_files, only: named_angular_output
    use solver_profile, only: open_solver_profile,close_solver_profile,solver_now,record_solver_stage
    use angular_verification, only: open_verification,close_verification
    use potential_index_profile, only: open_potential_profile,close_potential_profile
    use iso_fortran_env, only: real64
    implicit none (type,external)
    type(job) :: run
    integer, parameter :: mpi_rank=0
    type(snapshot_session) :: snapshots
    character(:), allocatable :: debug_file
    logical :: verify_requested
    integer :: basename_start
    character(:), allocatable :: timings_filename
    real(real64) :: preload_started

    call begin_job(run)
    call select_detail()
    debug_file=run%root//trim(run%state)//".rmcdhf.dbg"
    verify_requested=cfg_flag("--spin-angular-verify")
    timings_filename=cfg_text("--timings")
    call snapshots%configure()
    if (snapshots%replay/="".and.(verify_requested.or.timings_filename/="")) error stop "Read-only replay"
    if (snapshots%capture/="".or.snapshots%replay/="") snapshots%shards=[sha256(run%angular)]
    if (len_trim(timings_filename) > 0) then
        basename_start = scan(timings_filename, "/"//achar(92), back=.true.) + 1
        associate(name => timings_filename(basename_start:))
            if (named_angular_output(trim(name)) .or. name == run%mixing .or. &
                name == run%orbitals .or. &
                name == run%summary .or. &
                name == debug_file) error stop "Timings conflict with state output"
        end associate
        if (verify_requested .and. timings_filename(basename_start:) == trim(run%state)//".spin-angular.bits") &
            error stop "Timings conflict with verification output"
        call open_solver_profile(timings_filename)
        call open_potential_profile(trim(run%state)//".spin-angular","new")
    end if
    if (snapshots%replay/="") then
        if (.not.run%defaults) error stop "SCF replay requires default input settings"
        if (mpi_rank==0) open(newunit=summary_output_unit,status="scratch",action="write")
    else if (mpi_rank==0) then
        call run%check_output()
    end if
    call configure_debug_output(debug_file)
    call initialize_machine_constants()
    call initialize_physical_constants()
    if (mpi_rank==0.and.snapshots%replay=="") call open_summary_file(run%summary)
    call open_basis(run)
    preload_started = solver_now()
    call angular_input%preload()
    call record_solver_stage("angular_preload",0,0,0,solver_now()-preload_started, &
        sum(angular_input%file%blocks%contribution_count), &
        angular_input%sparse_bytes+angular_input%directory_bytes+angular_input%payload_bytes,"input")

    call read_options(run)
    if (mpi_rank==0.and.run%eol.and.snapshots%replay=="") call open_mixing_output(run%mixing)
    if (mpi_rank==0) then
        call run%describe()
        if (snapshots%replay/="") then
            write(*,'(a)') "  Snapshot replay"
        else if (run%eol) then
            write(*,'(a)') "  Initialization"
        end if
    end if
    if (verify_requested) call open_verification(trim(run%state)//".spin-angular.bits","new")
    call run_scf_iterations(run%eol,run%orbitals,run%options,snapshots,run%sort_by_error)
    if (mpi_rank==0.and.snapshots%replay=="") then
        call run%results()
        call report_snapshots(run%report,snapshots%capture)
        if (timings_filename/="") call run%report%output("Timings",timings_filename)
        if (verify_requested) call run%report%output("Verification",trim(run%state)//".spin-angular.bits")
    end if
    call close_verification()
    call close_potential_profile()
    call close_solver_profile()
    call finish_job(run)
end program rmcdhf_main
