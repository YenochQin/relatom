! Construct initial radial orbitals for an MCDHF calculation from orbital metadata and nuclear data.
program wfn_estimator_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use calculation_file_units, only: summary_output_unit
    use program_banners, only: wfn_estimator_banner, wfn_estimator_startup, estimator_startup_files
    use run_timer, only: begin_run_timer, finish_run_timer, write_run_stage
    use wfn_estimator_input, only: radial_input_options, parse_radial_options, load_radial_header
    use calculation_state_files, only: check_orbital_output
    use calculation_state_files, only: state_files, state_name_length, read_state_name, read_state_settings, files_for_state

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use open_summary_file_interface, only: open_summary_file
    use set_hydrogenic_screening_interface, only: set_hydrogenic_screening
    use read_calculation_options_interface, only: read_calculation_options
    use write_input_summary_interface, only: write_input_summary
    use generate_initial_radial_wavefunctions_interface, only: generate_initial_radial_wavefunctions
    use write_initial_wavefunction_summary_interface, only: write_initial_wavefunction_summary

    ! Module dependencies
    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

    ! Procedure interfaces
    use write_initial_radial_wavefunctions_interface, only: write_initial_radial_wavefunctions
    implicit none (type, external)
    type(state_files) :: calculation_files
    character(state_name_length+1) :: state_name
    integer :: core_subshell_count
    integer(int64) :: start_clock_count
    logical :: use_default_settings
    type(radial_input_options) :: input_options

    call parse_radial_options(input_options)
    call begin_run_timer(start_clock_count, "wfn-estimator", banner=wfn_estimator_banner, startup=wfn_estimator_startup, &
        input_files=estimator_startup_files(input_options%header_path))
    flush(output_unit)
    call read_state_name(state_name)
    call read_state_settings("Use default settings? (y/n)", use_default_settings)
    calculation_files = files_for_state(state_name)
    call check_orbital_output(calculation_files%initial_orbitals, writing_initial=.true.)
    if (input_options%header_path == "") input_options%header_path = calculation_files%header
    block
        ! Local declarations
        character(:), allocatable :: header_basename
        header_basename = input_options%header_path(scan(input_options%header_path, "/"//achar(92), back=.true.)+1:)
        if (header_basename == calculation_files%initial_orbitals .or. header_basename == calculation_files%estimate_debug .or. &
            header_basename == calculation_files%estimate_summary) error stop "Header uses a reserved output name"
    end block
    if (use_default_settings) then
        nondefault_options_flag = 0
    else
        nondefault_options_flag = 1
    end if

    call configure_debug_output(calculation_files%estimate_debug)
    call initialize_machine_constants
    call initialize_physical_constants
    if (nondefault_options_flag /= 0) call open_summary_file(calculation_files%estimate_summary)
    call write_run_stage("Input")
    write (output_unit, "(2x,a)") "State             "//trim(state_name), "Basis header      "//input_options%header_path
    call load_radial_header(input_options, core_subshell_count)
    call set_hydrogenic_screening (core_subshell_count)
    call read_calculation_options
    call write_input_summary(output_unit, state_name, input_options%header_path, core_subshell_count)
    flush(output_unit)
    if (nondefault_options_flag /= 0) then
        write (summary_output_unit, "(A)") "wfn-estimator"
        call write_input_summary(summary_output_unit, state_name, input_options%header_path, core_subshell_count)
    end if
    call generate_initial_radial_wavefunctions(calculation_files%orbitals)
    call orthogonalize_radial_orbitals
    ! The final table uses orthogonalized orbitals. The binary writer then releases the radial arrays.
    write (output_unit, "(/,A)") "Initial orbitals after orthogonalization"
    call write_initial_wavefunction_summary(output_unit)
    flush(output_unit)
    if (nondefault_options_flag /= 0) then
        write (summary_output_unit, "(/,A)") "Initial orbitals after orthogonalization"
        call write_initial_wavefunction_summary(summary_output_unit)
    end if
    call write_initial_radial_wavefunctions(calculation_files%initial_orbitals)
    write (output_unit, "(/,2A)") "Wrote initial wavefunction: ", calculation_files%initial_orbitals
    if (nondefault_options_flag /= 0) then
        write (summary_output_unit, "(/,2A)") "Wrote initial wavefunction: ", calculation_files%initial_orbitals
        close(summary_output_unit)
    end if

    call write_run_stage("Output")
    write (output_unit, "(2x,a)") "Initial orbitals  "//calculation_files%initial_orbitals
    call finish_run_timer(start_clock_count, "wfn-estimator")
end program wfn_estimator_main
