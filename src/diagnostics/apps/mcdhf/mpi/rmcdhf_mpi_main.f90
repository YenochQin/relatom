program rmcdhf_mpi_main
    use scf_job, only: job
    use scf_input, only: begin_job,open_basis,read_options,finish_job,open_summary_file,open_mixing_output
    use run_scf_iterations_mpi_interface, only: run_scf_iterations_mpi
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use mpi_state, only: mpi_rank
    use rmcdhf_mcp_io, only: read_mcp_options
    use scf_snapshot, only: snapshot_session,sha256
    use scf_detail, only: select_detail,report_snapshots
    use calculation_file_units, only: summary_output_unit
    use configure_debug_output_mpi_interface, only: configure_debug_output_mpi
    use mpi_f08, only: mpi_allgather,mpi_bcast,mpi_character,mpi_logical,mpi_comm_world,mpi_success
    use mpi_state, only: mpi_process_count
    use mpi_io_errors, only: abort_input_mpi
    use grasp_parameters, only: max_path_length
    use debug_output_settings, only: trace_rank
    use rmcdhf_mcp_io, only: start_mcp_logs,logging_enabled,verification_enabled
    implicit none (type,external)
    type(job) :: run
    type(snapshot_session) :: snapshots
    character(:), allocatable :: debug_file
    integer :: policy_status

    call begin_job(run)
    call select_detail()
    debug_file=run%root//trim(run%state)//".rmcdhf.dbg"
    trace_rank=mpi_rank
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
    call read_mcp_options(read_only=snapshots%replay/="")
    if (snapshots%replay/="") then
        if (.not.run%defaults) error stop "SCF replay requires default input settings"
        if (mpi_rank==0) open(newunit=summary_output_unit,status="scratch",action="write")
    else if (mpi_rank==0) then
        call run%check_output()
    end if
    call configure_debug_output_mpi(debug_file)
    call initialize_machine_constants()
    call initialize_physical_constants()
    if (mpi_rank==0.and.snapshots%replay=="") call open_summary_file(run%summary)
    if (snapshots%capture/="".or.snapshots%replay/="") then
        allocate(snapshots%shards(mpi_process_count))
        call mpi_allgather(sha256(run%angular),64,mpi_character,snapshots%shards,64,mpi_character,mpi_comm_world,policy_status)
        if (policy_status/=mpi_success) call abort_input_mpi()
    end if
    call open_basis(run)
    call read_options(run)
    if (mpi_rank==0.and.run%eol.and.snapshots%replay=="") call open_mixing_output(run%mixing)
    if (snapshots%replay=="") call start_mcp_logs(trim(run%state)//".spin-angular")
    if (mpi_rank==0) then
        call run%describe()
        if (snapshots%replay/="") then
            write(*,'(a)') "  Snapshot replay"
        else if (run%eol) then
            write(*,'(a)') "  Initialization"
        end if
    end if
    call run_scf_iterations_mpi(run%eol,run%orbitals,run%options,snapshots,run%sort_by_error)
    if (mpi_rank==0.and.snapshots%replay=="") then
        call run%results()
        call report_snapshots(run%report,snapshots%capture)
        if (logging_enabled) call run%report%output("Angular trace","<scratch>/<rank>/"//trim(run%state)//".spin-angular.io.csv")
        if (verification_enabled) call run%report%output("Verification","<scratch>/<rank>/"//trim(run%state)//".spin-angular.bits")
    end if
    call finish_job(run)
end program rmcdhf_mpi_main
