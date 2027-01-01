! Transform the initial and final wavefunctions to biorthogonal orbital sets for transition
! calculations.
! Counter-transform the mixing coefficients so the initial and final atomic states are preserved.
program biorthtransform_main
    use biorthogonal_angular_cache, only: capture_cache_basis, validate_cache_pair
    use application_config, only: load_config, cfg_flag, cfg_source, cfg_text
    use terminal_output, only: startup_rule
    use, intrinsic :: iso_fortran_env, only: int64, output_unit, real64
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults,       only: nondefault_options_flag, angular_output_dump_flag
    use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals
    use run_report, only: terminal_report
    use biorthogonal_state_files, only: report_biorthogonal_files
    use biorthogonal_transition_selection, only: report_biorthogonal_inputs
    use biorthogonal_state_files, only: biorthogonal_pair, files_for_biorthogonal_pair, &
        begin_biorthogonal_output, complete_biorthogonal_output
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data

    use configure_radial_grid_interface, only: configure_radial_grid

    use radial_operations, only: initialize_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights

    use calculation_state_files, only: state_name_length
    use select_biorthogonal_symmetries_interface, only: select_biorthogonal_symmetries
    use load_merged_csf_basis_interface, only: load_merged_csf_basis
    use copy_state_csf_data_interface, only: copy_state_csf_data
    use prepare_biorthogonal_subshells_interface, only: prepare_biorthogonal_subshells
    use biorthogonal_initial_wavefunction_input, only: read_initial_radial_wavefunctions
    use biorthogonal_final_wavefunction_input, only: read_final_radial_wavefunctions
    use biorthogonal_rotation, only: rotate_pair
    use transformed_wavefunction_output, only: write_transformed_radial_wavefunctions
    use prepare_biorthogonal_mcp_interface, only: prepare_biorthogonal_mcp

    use program_banners, only: biorthtransform_banner, biorthtransform_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    implicit none (type, external)
    integer :: mixing_file_kind, initial_core_subshell_count, &
        & final_core_subshell_count
    integer(int64) :: start_clock_count
    type(terminal_report) :: report
    integer :: written(2)
    character(state_name_length+1) :: state_names(2)
    character(len(nucleus_data_filename)) :: nucleus_file_path

    type(biorthogonal_pair) :: state_pair
    character(64) :: csf_basis_ids(2)

    call begin_run_timer (start_clock_count, "BIORTHTRANSFORM", banner=biorthtransform_banner, &
        defer_rule=.true., startup=biorthtransform_startup)
    nucleus_file_path = nucleus_data_filename
    write (output_unit, "(a)") "Output: biorth/<initial>/<final>/<mcdhf|ci>/", &
        "  Two orbital files, two mixing files and a manifest", &
        "  name1.biorth.angular.cache, name2.biorth.angular.cache"
    write (output_unit, "(a)") startup_rule

    call load_config("biorthtransform")
    nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
    angular_output_dump_flag = merge(1,0,cfg_flag("dump_angular_data",.true.))
    mixing_file_kind = merge(0,1,cfg_source())
    ! Initialize machine-dependent constants.
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Read the nuclear parameters from nucleus.nml.
    call read_nucleus_data (nucleus_file_path)
    ! Choose the radial grid parameters.
    call configure_radial_grid
    ! Build the radial grid.
    call initialize_radial_grid
    ! Initialize the radial integration and derivative stencils.
    call initialize_radial_stencil_weights
    ! Resolve the input paths and prepare output for the transformed orbitals and mixing coefficients.
    state_names(1) = cfg_text("conf")
    state_names(2) = cfg_text("final_state")
    state_pair = files_for_biorthogonal_pair(state_names, mixing_file_kind == 0, ".")
    if (state_names(1) == state_names(2)) then
        call report_biorthogonal_inputs(report, state_pair)
        write(output_unit, "(a)") "Same state on both sides. Use the original orbital and mixing files."
        call finish_run_timer (start_clock_count)
        stop
    end if
    call select_biorthogonal_symmetries()
    call report_biorthogonal_inputs(report, state_pair)
    ! Load the initial-state CSF descriptors.
    call load_merged_csf_basis (state_names(1), initial_core_subshell_count,1)
    csf_basis_ids(1) = loaded_csf_basis_id
    ! Preserve the initial-state data before loading the final state.
    call copy_state_csf_data (1)
    call capture_cache_basis(1, 1, 0)
    ! Load the final-state CSF descriptors.
    call load_merged_csf_basis (state_names(2), final_core_subshell_count,2)
    csf_basis_ids(2) = loaded_csf_basis_id
    ! Preserve the final-state data for the transformation.
    call copy_state_csf_data (2)
    call capture_cache_basis(2, 1, 0)
    ! Group the initial and final orbitals by kappa.
    call prepare_biorthogonal_subshells (initial_core_subshell_count, final_core_subshell_count)
    call begin_biorthogonal_output(state_pair)
    call validate_cache_pair(state_names)
    ! Read the initial and final radial orbital sets.
    call read_initial_radial_wavefunctions (state_names(1))
    call read_final_radial_wavefunctions (state_names(2))
    call rotate_pair()
    ! Write the transformed radial functions to file
    call write_transformed_radial_wavefunctions (state_pair%transition_files)
    deallocate(initial_radial_orbitals, final_radial_orbitals)
    ! Use each state's angular coefficients to counter-transform its mixing coefficients.
    call prepare_biorthogonal_mcp(state_names(1), 1, mixing_file_kind, &
        state_pair%transition_files(1)%mixing, written(1))
    call prepare_biorthogonal_mcp(state_names(2), 2, mixing_file_kind, &
        state_pair%transition_files(2)%mixing, written(2))

    call complete_biorthogonal_output(state_pair, state_names, csf_basis_ids)
    call report_biorthogonal_files(report, state_pair, state_names, written)
    call finish_run_timer (start_clock_count)

    stop
end program biorthtransform_main
