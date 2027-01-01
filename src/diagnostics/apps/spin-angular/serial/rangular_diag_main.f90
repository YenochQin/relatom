program rangular_diag_main
    use application_config, only: load_config, cfg_int
    use angular_serial_run
    use rangular_input, only: load_angular_block, close_angular_input
    use mcp_angular_coefficients, only: compute_spin_angular_coefficients
    use hamiltonian_symmetry_blocks, only: symmetry_block_count
    use run_timer, only: finish_run_timer
    use iso_fortran_env, only: int64
    use orbital_csf_basis, only: csf_count,max_orbitals
    use csf_coupling_data, only: csf_angular_code_count
    use angular_reports, only: report_options, read_report_options, open_serial_reports
    use angular_lifetime, only: angular_snapshot,serial_descriptors
    use angular_record_trace, only: close_angular_record_trace
    use rangular_profile, only: stage_clock, record_stage, close_stage_profile
    use angular_cache_statistics, only: close_cache_report
    implicit none (type, external)
    type(serial_run) :: run
    integer :: cache_mib,block,status
    type(report_options) :: reports
    integer(int64) :: program_start, started, bytes

    call load_config("spin-angular")
    cache_mib = cfg_int("reuse_cache_mib")
    call read_report_options(reports,cache_mib)
    call configure_serial(run,cache_mib)
    call open_serial_reports(run%input,reports,cache_mib)
    call select_state(run)
    program_start = stage_clock()
    started = stage_clock()
    call read_header(run)
    call record_stage("input_header",0,started,int(csf_count,int64),storage="descriptors")
    started = stage_clock()
    call prepare_generation(run)
    call record_stage("setup_including_interaction_input",0,started)
    do block=1,symmetry_block_count
        call angular_snapshot("before_csf",0,block)
        call select_block(run,block)
        started = stage_clock()
        bytes = (4_int64*max_orbitals+csf_angular_code_count)*csf_count
        call serial_descriptors%request('csf',0,block,bytes)
        call allocate_descriptors(status)
        call serial_descriptors%acquire(status,promised=bytes)
        call check_allocation(status,block)
        call record_stage("csf_allocation",block,started)
        started = stage_clock()
        call load_angular_block(run%input,block)
        call serial_descriptors%touch()
        call record_stage("csf_load",block,started,int(csf_count,int64),storage="descriptors")
        call angular_snapshot("loaded_csf",0,block)
        call compute_spin_angular_coefficients(block,run%output)
    end do
    call publish(run)
    call angular_snapshot("published",0,0)
    started=stage_clock()
    call verify(run)
    call record_stage("formal_reopen_verify",0,started,storage="formal")
    call angular_snapshot("verified",0,0)
    call close_angular_input(run%input)
    call close_angular_record_trace()
    call record_stage("program_total_including_interaction_input",0,program_start)
    call close_stage_profile()
    call close_cache_report()
    call finish_output(run)
    call run%report%output("Timings",reports%timings)
    call run%report%output("Presort records",reports%records)
    call run%report%output("Reuse statistics",reports%statistics)
    call finish_run_timer(run%started)
end program rangular_diag_main
