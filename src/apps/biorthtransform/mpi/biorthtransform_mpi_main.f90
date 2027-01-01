! Coordinate the MPI calculation of biorthogonal orbitals and transformed mixing coefficients.
! Counter-transform the mixing coefficients so the initial and final atomic states are preserved.
program biorthtransform_mpi_main
    use biorthogonal_angular_cache, only: capture_cache_basis, validate_cache_pair
    use open_biorthogonal_angular_cache_interface, only: agree_generation
    use application_config, only: cfg_flag, cfg_source, cfg_text
    use, intrinsic :: iso_fortran_env, only: output_unit
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use nucleus_data_format, only: nucleus_data_filename
    use grasp_parameters,   only: max_path_length
    use calculation_input_defaults,       only: nondefault_options_flag, angular_output_dump_flag
    use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals
    use mpi_state, only: mpi_barrier, mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_process_count, mpi_rank, &
        processor_name, processor_name_length
    use run_report, only: terminal_report
    use biorthogonal_state_files, only: report_biorthogonal_files
    use biorthogonal_transition_selection, only: report_biorthogonal_inputs
    use biorthogonal_state_files, only: biorthogonal_pair, files_for_biorthogonal_pair, &
        begin_biorthogonal_output, complete_biorthogonal_output
    use mpi_f08, only: mpi_success
    use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use mpi_nucleus_input, only: read_mpi_nucleus_data

    use configure_radial_grid_interface, only: configure_radial_grid

    use radial_operations, only: initialize_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights

    use calculation_state_files, only: state_name_length
    use select_biorthogonal_symmetries_interface, only: select_biorthogonal_symmetries
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_shared_csf_descriptors, only: shared_csf_pool
    use copy_state_csf_data_interface, only: copy_state_csf_data
    use biorthogonal_transition_selection, only: restrict_j_symmetries_flag, selected_initial_two_j_plus_one, &
        selected_final_two_j_plus_one, selected_initial_j_count, selected_final_j_count
    use prepare_biorthogonal_subshells_interface, only: prepare_biorthogonal_subshells
    use biorthogonal_initial_wavefunction_input, only: read_initial_radial_wavefunctions
    use biorthogonal_final_wavefunction_input, only: read_final_radial_wavefunctions
    use biorthogonal_rotation, only: rotate_pair
    use transformed_wavefunction_output, only: write_transformed_radial_wavefunctions

    use log_factorial_table, only: initialize_log_factorial_table

    use biorthogonal_occupations, only: occupation_table, prepare_occupations
    use read_biorthogonal_mcp_interface, only: read_biorthogonal_mcp

    use program_banners, only: biorthtransform_banner, biorthtransform_startup
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application

    use write_biorthogonal_mcp_interface, only: write_biorthogonal_mcp
    implicit none (type, external)
    integer :: mixing_file_kind, initial_core_subshell_count, &
        & final_core_subshell_count
    integer(int64) :: start_clock_count
    type(terminal_report) :: report
    integer :: written(2)
    character(state_name_length+1) :: state_names(2)
    character(:), allocatable :: nucleus_file_path
    character(max_path_length) :: startup_directory, permanent_directory, rank_scratch_root
    character(len(startup_directory)+1+len(state_names)) :: state_path_prefixes(2)
    ! Initialize MPI and set up the I/O and scratch directories.
    type(biorthogonal_pair) :: state_pair
    type(shared_csf_pool), asynchronous :: basis_pool
    character(64) :: csf_basis_ids(2)

    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,            &
        startup_directory, permanent_directory, rank_scratch_root, "BIORTHTRANSFORM_MPI", banner=biorthtransform_banner, &
            startup=biorthtransform_startup, &
        config_app="biorthtransform")

    nucleus_file_path = trim(startup_directory)//"/"//nucleus_data_filename

    nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
    angular_output_dump_flag = merge(1,0,cfg_flag("dump_angular_data",.true.))
    mixing_file_kind = merge(0,1,cfg_source())
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Read the nuclear parameters from nucleus.nml.
    call read_mpi_nucleus_data (nucleus_file_path)
    ! Choose the radial grid parameters.
    call configure_radial_grid
    ! Build the radial grid.
    call initialize_radial_grid
    ! Initialize the radial integration and derivative stencils.
    call initialize_radial_stencil_weights
    ! Resolve the input paths and prepare output for the transformed orbitals and mixing coefficients.
    state_names(1) = cfg_text("conf")
    state_names(2) = cfg_text("final_state")
    state_pair = files_for_biorthogonal_pair(state_names, mixing_file_kind == 0, trim(startup_directory))
    if (state_names(1) == state_names(2)) then
        if (mpi_rank == 0) call report_biorthogonal_inputs(report, state_pair)
        if (mpi_rank == 0) write(output_unit, "(a)") &
            "Same state on both sides. Use the original orbital and mixing files."
        call finish_mpi_application (mpi_rank, start_clock_count)
        stop
    end if
    if (mpi_rank == 0) call select_biorthogonal_symmetries()
    if (mpi_rank == 0) call report_biorthogonal_inputs(report, state_pair)
    call mpi_bcast(restrict_j_symmetries_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
    if (restrict_j_symmetries_flag == 1) then
        call mpi_bcast(selected_initial_j_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(selected_initial_two_j_plus_one, selected_initial_j_count, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(selected_final_j_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(selected_final_two_j_plus_one, selected_final_j_count, mpi_integer, 0, mpi_comm_world, mpi_error_code)
    end if
    state_path_prefixes(1) = trim(startup_directory) // "/" // trim(state_names(1))
    state_path_prefixes(2) = trim(startup_directory) // "/" // trim(state_names(2))
    ! Load the initial-state CSF descriptors.
    call load_csf_basis_mpi(state_path_prefixes(1), initial_core_subshell_count, basis_pool)
    csf_basis_ids(1) = basis_pool%basis_ids(1)
    ! Preserve the initial-state data before loading the final state.
    call copy_state_csf_data (1)
    call capture_cache_basis(1, mpi_process_count, mpi_rank)
    call basis_pool%release()
    ! Load the final-state CSF descriptors.
    call load_csf_basis_mpi(state_path_prefixes(2), final_core_subshell_count, basis_pool)
    csf_basis_ids(2) = basis_pool%basis_ids(1)
    ! Preserve the final-state data for the transformation.
    call copy_state_csf_data (2)
    call capture_cache_basis(2, mpi_process_count, mpi_rank)
    call basis_pool%release()
    ! Group the initial and final orbitals by kappa.
    call prepare_biorthogonal_subshells (initial_core_subshell_count, final_core_subshell_count)
    if (mpi_rank == 0) call begin_biorthogonal_output(state_pair, abort_input_mpi)
    call mpi_barrier(mpi_comm_world, mpi_error_code)
    call validate_cache_pair(state_names, agree_generation)
    ! Read the initial and final radial orbital sets.
    call read_initial_radial_wavefunctions (state_path_prefixes(1), abort_input_mpi, &
        report_progress=mpi_rank == 0)
    call read_final_radial_wavefunctions (state_path_prefixes(2), abort_input_mpi, &
        report_progress=mpi_rank == 0)
    call rotate_pair()
    if (mpi_rank == 0) call write_transformed_radial_wavefunctions(state_pair%transition_files)
    deallocate(initial_radial_orbitals, final_radial_orbitals)
    ! Prepare angular coefficients and counter-transform the initial state's mixing coefficients.
    call load_csf_basis_mpi(state_path_prefixes(1), pool=basis_pool)
    call basis_pool%bind()
    call initialize_log_factorial_table
    call write_biorthogonal_mcp(state_names(1), 1, written(1))
    block
        type(occupation_table) :: occupations
        call prepare_occupations(occupations, 1, mpi_rank, mpi_process_count)
        call basis_pool%release()
        call read_biorthogonal_mcp(state_names(1),startup_directory,1,mixing_file_kind, &
            state_pair%transition_files(1)%mixing, occupations)
    end block

    ! Prepare angular coefficients and counter-transform the final state's mixing coefficients.
    call load_csf_basis_mpi(state_path_prefixes(2), pool=basis_pool)
    call basis_pool%bind()
    call write_biorthogonal_mcp(state_names(2), 2, written(2))
    block
        type(occupation_table) :: occupations
        call prepare_occupations(occupations, 2, mpi_rank, mpi_process_count)
        call basis_pool%release()
        call read_biorthogonal_mcp(state_names(2),startup_directory,2,mixing_file_kind, &
            state_pair%transition_files(2)%mixing, occupations)
    end block

    call mpi_barrier(mpi_comm_world, mpi_error_code)
    if (mpi_error_code /= mpi_success) call fail_input_io_mpi(mpi_error_code, -1, "Completing both biorthogonal states")
    if (mpi_rank == 0) call complete_biorthogonal_output(state_pair, state_names, csf_basis_ids, abort_input_mpi)
    if (mpi_rank == 0) call report_biorthogonal_files(report, state_pair, state_names, written, mpi_process_count)
    call finish_mpi_application (mpi_rank, start_clock_count)
    stop
end program biorthtransform_mpi_main
