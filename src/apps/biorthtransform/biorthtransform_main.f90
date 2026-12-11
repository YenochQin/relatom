! Transform the initial and final wavefunctions to biorthogonal orbital sets for transition
! calculations.
! Counter-transform the mixing coefficients so the initial and final atomic states are preserved.
program biorthtransform_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, output_unit, real64
    use nucleus_data_format, only: nucleus_data_filename
    use grasp_parameters,   only: max_orbitals, max_radial_points
    use calculation_input_defaults,       only: nondefault_options_flag, angular_output_dump_flag
    use biorthogonal_subshell_layout,         only: max_biorthogonal_kappa_groups, kappa_group_count, &
        initial_orbital_counts_by_group, final_orbital_counts_by_group
    use biorthogonal_orbital_sets,         only: initial_orbital_count, final_orbital_count
    use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals
    use biorthogonal_orbital_rotations,         only: initial_orbital_rotation_values, final_orbital_rotation_values
    use biorthogonal_state_files, only: report_pair_inputs, biorthogonal_pair, files_for_biorthogonal_pair, &
        begin_biorthogonal_output, complete_biorthogonal_output
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use yes_no_input, only: read_yes_no
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data

    ! Procedure interfaces
    use configure_radial_grid_interface, only: configure_radial_grid

    ! Module dependencies
    use radial_grid_setup, only: initialize_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights

    ! Procedure interfaces
    use calculation_state_files, only: state_name_length, read_state_pair
    use select_biorthogonal_symmetries_interface, only: select_biorthogonal_symmetries
    use load_merged_csf_basis_interface, only: load_merged_csf_basis
    use copy_state_csf_data_interface, only: copy_state_csf_data
    use prepare_biorthogonal_subshells_interface, only: prepare_biorthogonal_subshells
    use biorthogonal_initial_wavefunction_input, only: read_initial_radial_wavefunctions
    use biorthogonal_final_wavefunction_input, only: read_final_radial_wavefunctions
    use calculate_orbital_overlap_matrix_interface, only: calculate_orbital_overlap_matrix
    use calculate_subshell_overlap_interface, only: calculate_subshell_overlap
    use transform_orbital_sets_interface, only: transform_orbital_sets
    use write_transformed_radial_wavefunctions_interface, only: write_transformed_radial_wavefunctions
    use prepare_biorthogonal_mcp_interface, only: prepare_biorthogonal_mcp

    ! Module dependencies
    use program_banners, only: biorthtransform_banner, biorthtransform_startup
    use run_timer, only: begin_run_timer, finish_run_timer, write_run_stage
    implicit none (type, external)
    integer, parameter :: orbital_transformation_workspace_size = 10000000
    integer :: unused_initial_inactive_counts(max_biorthogonal_kappa_groups), &
        & unused_final_inactive_counts(max_biorthogonal_kappa_groups)
    integer :: global_trace_level, local_trace_level, trace_level, mixing_file_kind, initial_core_subshell_count, &
        & final_core_subshell_count, mxl
    integer(int64) :: start_clock_count
    real(real64) :: orbital_transformation_workspace(orbital_transformation_workspace_size)
    real(real64) :: initial_orbital_rotation_matrices(max_biorthogonal_kappa_groups*max_biorthogonal_kappa_groups)
    real(real64)   :: radial_overlap_matrix(max_orbitals, max_orbitals)
    real(real64) :: final_orbital_rotation_matrices(max_biorthogonal_kappa_groups*max_biorthogonal_kappa_groups)
    logical :: use_default_settings
    logical :: dump_angular_data
    logical :: read_ci_mixing
    character(state_name_length+1) :: state_names(2)
    character(len=128) :: nucleus_file_path

    type(biorthogonal_pair) :: state_pair
    character(64) :: csf_basis_ids(2)

    call begin_run_timer (start_clock_count, "BIORTHTRANSFORM", banner=biorthtransform_banner, &
        startup=biorthtransform_startup)
    nucleus_file_path = nucleus_data_filename
    ! Debug flags
    global_trace_level = 0
    local_trace_level = 0
    trace_level = max0(local_trace_level,global_trace_level)
    write(output_unit,*) "This program transforms the initial and final wave"
    write(output_unit,*) "functions so that standard tensor albegra can be"
    write(output_unit,*) "used in evaluation of the transition parameters"
    write(output_unit,*) "              name2_desc.parquet, name2.wfn, name2.mix/name2.cimix         "
    write (output_unit, *) "              name1.biorth.angular.cache, name2.biorth.angular.cache (optional angular files)"
    write(output_unit,*) "Output: biorth/<initial>/<final>/<mcdhf|ci>/ (two orbitals, two mixing files, manifest)"
    write(output_unit,*) "              name1.biorth.angular.cache, name2.biorth.angular.cache (angular files)"
    write(output_unit,*)

    use_default_settings = read_yes_no("Default settings? (y/n)")
    if (use_default_settings) then
        nondefault_options_flag = 0
        angular_output_dump_flag = 1
    else
        nondefault_options_flag = 1
        dump_angular_data = read_yes_no("Dump angular data on file? (y/n)")
        if (dump_angular_data) then
            angular_output_dump_flag = 1
        else
            angular_output_dump_flag = 0
        end if
    end if
    read_ci_mixing = read_yes_no("Read mixing coefficients from a configuration interaction calculation? (y/n)")
    if (read_ci_mixing) then
        mixing_file_kind = 0
    else
        mixing_file_kind = 1
    end if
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
    call read_state_pair(state_names(1), state_names(2))
    if (state_names(1) == state_names(2)) then
        write(output_unit, "(a)") "Same state on both sides. Run transition with the original orbital and mixing files."
        call finish_run_timer (start_clock_count, "BIORTHTRANSFORM")
        stop
    end if
    state_pair = files_for_biorthogonal_pair(state_names, mixing_file_kind == 0, ".")
    call report_pair_inputs(state_pair, state_names, include_transformed=.false.)
    call select_biorthogonal_symmetries()
    ! Load the initial-state CSF descriptors.
    call load_merged_csf_basis (state_names(1), initial_core_subshell_count,1)
    csf_basis_ids(1) = loaded_csf_basis_id
    ! Preserve the initial-state data before loading the final state.
    call copy_state_csf_data (1)
    ! Load the final-state CSF descriptors.
    call load_merged_csf_basis (state_names(2), final_core_subshell_count,2)
    csf_basis_ids(2) = loaded_csf_basis_id
    ! Preserve the final-state data for the transformation.
    call copy_state_csf_data (2)
    ! Group the initial and final orbitals by kappa.
    call prepare_biorthogonal_subshells (global_trace_level, initial_core_subshell_count, final_core_subshell_count)
    call begin_biorthogonal_output(state_pair)
    ! Read the initial and final radial orbital sets.
    call read_initial_radial_wavefunctions (state_names(1), global_trace_level)
    call read_final_radial_wavefunctions (state_names(2), global_trace_level)
    ! Calculate the radial overlap matrices
    write (output_unit, *)
    write (output_unit, *) " ******************************************"
    write (output_unit, *) "  Overlap matrix before orbital rotations"
    write (output_unit, *) " *****************************************"
    write (output_unit, *)

    call calculate_orbital_overlap_matrix

    call calculate_subshell_overlap (radial_overlap_matrix, initial_orbital_count, final_orbital_count)

    mxl = kappa_group_count
    ! Transform the orbitals and build the CI counter-rotation matrices.
    call transform_orbital_sets (initial_radial_orbitals, &
        initial_orbital_counts_by_group, unused_initial_inactive_counts, &
        final_radial_orbitals, &
        final_orbital_counts_by_group, unused_final_inactive_counts, max_radial_points, kappa_group_count, &
            & orbital_transformation_workspace, &
            orbital_transformation_workspace_size, &
            & global_trace_level, &
        initial_orbital_rotation_matrices, initial_orbital_rotation_values, final_orbital_rotation_matrices, &
            & final_orbital_rotation_values)
    write (output_unit, *)
    write (output_unit, *) " ****************************************"
    write (output_unit, *) "  Overlap matrix after orbital rotations"
    write (output_unit, *) " ****************************************"
    write (output_unit, *)

    call calculate_orbital_overlap_matrix
    ! Write the transformed radial functions to file
    call write_transformed_radial_wavefunctions (state_pair%transition_files)
    deallocate(initial_radial_orbitals, final_radial_orbitals)
    ! Use each state's angular coefficients to counter-transform its mixing coefficients.
    call write_run_stage("Biorthogonal transformation")
    call prepare_biorthogonal_mcp (state_names(1), 1, global_trace_level, mixing_file_kind, state_pair%transition_files(1)%mixing)
    call prepare_biorthogonal_mcp (state_names(2), 2, global_trace_level, mixing_file_kind, state_pair%transition_files(2)%mixing)

    call complete_biorthogonal_output(state_pair, state_names, csf_basis_ids)
    call finish_run_timer (start_clock_count, "BIORTHTRANSFORM")

    stop
end program biorthtransform_main
