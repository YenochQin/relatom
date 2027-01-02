! MPI run state. Rank zero owns input while each rank publishes its own shard.
module angular_mpi_run
    use ci_cache_io, only: set_angular_startup
    use iso_fortran_env, only: int64
    use application_config, only: cfg_text, cfg_flag
    use angular_arguments, only: resolve_files
    use grasp_parameters, only: max_path_length
    use run_report, only: terminal_report, report_for_rank
    use mcp_generation_options, only: use_first_order_restriction
    use calculation_file_units, only: summary_output_unit
    use angular_reader, only: angular_dataset
    use angular_output, only: angular_writer, angular_parent
    use mpi_angular_shards, only: angular_shard_path, open_angular_shards
    use angular_parent_input, only: open_parent, check_parent_shards
    use angular_sort_budget, only: read_sort_policy, sort_policy
    use mpi_memory_budget, only: open_memory_domain, close_memory_domain
    use mpi_f08, only: mpi_comm, mpi_barrier, mpi_comm_world, mpi_success
    use mpi_io_errors, only: fail_input_io_mpi
    use rangular_mpi_input, only: mpi_angular_input_options, load_mpi_angular_header, close_mpi_angular_input
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use orbital_csf_basis, only: csf_count
    use calculation_state_files, only: state_files, state_name_length, files_for_state
    use machine_constants, only: initialize_machine_constants
    use rangular_input_summary, only: write_input_summary, report_angular_input, report_angular_block
    use log_factorial_table, only: initialize_log_factorial_table
    use program_banners, only: spin_angular_banner, spin_angular_startup, angular_startup_files
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use open_mcp_outputs_mpi_interface, only: open_mcp_outputs_mpi
    implicit none (type, external)
    private
    public :: start_run, read_header, prepare_generation, select_block, select_parent
    public :: finish_generation, wait_for_shards, verify, finish_output, list_outputs

    integer, parameter :: maximum_input_symmetry_blocks = 50
    type, public :: distributed_run
        type(mpi_angular_input_options) :: input
        type(angular_writer) :: output
        type(angular_parent) :: reuse
        type(sort_policy) :: policy
        type(mpi_comm) :: domain
        type(state_files) :: files
        type(terminal_report) :: report
        character(max_path_length) :: startup,permanent
        character(:), allocatable :: path
        character(state_name_length+1) :: state
        character(8) :: labels(maximum_input_symmetry_blocks)
        integer(int64) :: started
        integer :: core
        logical :: previous
    end type
contains
    subroutine start_run(run)
        type(distributed_run), intent(inout) :: run
        character(max_path_length) :: scratch
        call initialize_mpi_runtime_with_status(mpi_rank,mpi_process_count,processor_name,processor_name_length, &
            run%started,run%startup,run%permanent,scratch,"RANGULAR_MPI",banner=spin_angular_banner, &
            startup=spin_angular_startup,input_files=angular_startup_files(""),config_app="spin-angular")
        call set_angular_startup(run%startup)
        call resolve_files(run%input)
        run%report = report_for_rank(mpi_rank,mpi_process_count)
        run%policy = read_sort_policy()
        call open_memory_domain(run%domain,policy=run%policy%mode,cap=run%policy%cap)
        run%state = cfg_text("conf")
        run%path = angular_shard_path(run%startup,scratch)
        run%previous = cfg_flag("reuse")
        call check_parent_shards(run%path,run%previous)
        run%files = files_for_state(run%state)
        if (run%input%input_filename=="") run%input%input_filename = run%files%descriptors
    end subroutine

    subroutine read_header(run)
        type(distributed_run), intent(inout) :: run
        call initialize_machine_constants()
        call load_mpi_angular_header(run%input,run%permanent,run%core,size(run%labels),run%labels)
    end subroutine

    subroutine prepare_generation(run)
        type(distributed_run), intent(inout) :: run
        if (run%previous) call open_parent(run%reuse,run%path,run%input%descriptors,run%core,run%labels)
        call open_mcp_outputs_mpi(run%core,run%path,run%input%descriptors,run%output)
        if (mpi_rank==0) call report_angular_input(run%report,run%previous)
        if (use_first_order_restriction .and. mpi_rank==0) call write_input_summary()
        call initialize_log_factorial_table()
    end subroutine

    subroutine select_block(run,index)
        type(distributed_run), intent(in) :: run
        integer, intent(in) :: index
        csf_count = csf_counts_by_block(index)
        if (mpi_rank==0) call report_angular_block(index,run%labels(index),csf_count)
    end subroutine

    subroutine select_parent(run,index)
        type(distributed_run), intent(inout) :: run
        integer, intent(in) :: index
        if (allocated(run%reuse%blocks)) run%reuse%block = run%reuse%blocks(index)
    end subroutine

    subroutine finish_generation(run)
        type(distributed_run), intent(inout) :: run
        call close_memory_domain(run%domain)
        if (allocated(run%reuse%blocks)) call run%reuse%dataset%close()
    end subroutine

    subroutine wait_for_shards(operation)
        character(*), intent(in) :: operation
        integer :: status
        call mpi_barrier(mpi_comm_world,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,operation)
    end subroutine

    subroutine verify(run)
        use ci_cache_io, only: ci_batch_commit
        type(distributed_run), intent(in) :: run
        type(angular_dataset) :: published
        call open_angular_shards(published,run%output%path,symmetry_block_count)
        call run%output%verify_publication(published)
        call wait_for_shards("Seal angular order receipts")
        if (mpi_rank==0) call ci_batch_commit()
    end subroutine

    subroutine finish_output(run)
        type(distributed_run), intent(inout) :: run
        call close_mpi_angular_input(run%input)
        if (summary_output_unit /= -1) close(summary_output_unit)
    end subroutine

    subroutine list_outputs(run)
        type(distributed_run), intent(inout) :: run
        call run%report%output("Angular data","<scratch>/mpi_<rank>.spin-angular")
        call run%report%output("Summary","<scratch>/000/fort.24",written=summary_output_unit /= -1)
    end subroutine
end module angular_mpi_run
