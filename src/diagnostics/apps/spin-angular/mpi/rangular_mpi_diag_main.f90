program rangular_mpi_diag_main
    use config_file, only: report_angular_identity
    use angular_mpi_run
    use mpi_utilities, only: finish_mpi_application
    use mpi_state, only: mpi_rank
    use mpi_shared_csf_descriptors, only: allocate_shared_csf
    use rangular_mpi_input, only: load_mpi_angular_block
    use mcp_angular_coefficients_mpi, only: compute_spin_angular_coefficients_mpi
    use hamiltonian_symmetry_blocks, only: symmetry_block_count
    use orbital_csf_basis, only: csf_count
    use iso_fortran_env, only: int64
    use angular_reports, only: report_options, read_report_options, open_rank_reports, csv_template
    use angular_lifetime, only: angular_snapshot
    use mpi_shared_csf_descriptors, only: resident_csf_bytes
    use angular_record_trace, only: close_angular_record_trace
    use rangular_profile, only: stage_clock, record_stage, close_stage_profile
    implicit none (type, external)
    type(distributed_run) :: run
    integer :: block
    type(report_options) :: reports
    integer(int64) :: program_start,started,wait_start

    if (report_angular_identity()) stop
    call start_run(run)
    call read_report_options(reports)
    call open_rank_reports(run%input,reports,mpi_rank)
    program_start = stage_clock()
    started = stage_clock()
    call read_header(run)
    call record_stage("input_header_and_broadcast",0,started,storage="descriptors")
    started = stage_clock()
    call prepare_generation(run)
    call record_stage("spin_angular_setup_including_interaction_input",0,started)
    do block=1,symmetry_block_count
        call angular_snapshot("before_csf",mpi_rank,block)
        call select_block(run,block)
        started = stage_clock()
        call allocate_shared_csf(csf_count,block=block)
        call record_stage("csf_allocation",block,started,int(csf_count,int64))
        started = stage_clock()
        call load_mpi_angular_block(run%input,block)
        call record_stage("csf_load_and_broadcast",block,started,int(csf_count,int64),storage="descriptors")
        call select_parent(run,block)
        call angular_snapshot("loaded_csf",mpi_rank,block,resident_csf_bytes())
        call compute_spin_angular_coefficients_mpi(block,run%output,run%reuse,run%domain,run%policy)
    end do
    call finish_generation(run)

    started = stage_clock()
    call run%output%prepare_completion()
    wait_start = stage_clock()
    call wait_for_shards("Prepare angular shards")
    call record_stage("formal_prepare_wait",0,wait_start,storage="mpi")
    call run%output%finish()
    wait_start = stage_clock()
    call wait_for_shards("Complete angular shards")
    call record_stage("formal_seal_wait",0,wait_start,storage="mpi")
    call run%output%publish()
    call angular_snapshot("published",mpi_rank,0)
    wait_start = stage_clock()
    call wait_for_shards("Publish angular shards")
    call record_stage("formal_publish_wait",0,wait_start,storage="mpi")
    wait_start = stage_clock()
    call verify(run)
    call record_stage("formal_reopen_verify",0,wait_start,storage="formal")
    call angular_snapshot("verified",mpi_rank,0)
    wait_start = stage_clock()
    call wait_for_shards("Verify published angular shards")
    call record_stage("formal_verify_wait",0,wait_start,storage="mpi")
    call record_stage("directory_and_publish",0,started,run%output%group_count,storage="ANG-CSFS")
    call close_angular_record_trace()
    call finish_output(run)
    call record_stage("program_before_finalize_including_interaction_input",0,program_start)
    call close_stage_profile()
    call list_outputs(run)
    call run%report%output("Timings",csv_template(reports%timings))
    call run%report%output("Presort records",csv_template(reports%records))
    call finish_mpi_application(mpi_rank,run%started)
end program rangular_mpi_diag_main
