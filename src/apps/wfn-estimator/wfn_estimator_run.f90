! Construct initial radial orbitals for an MCDHF calculation from orbital metadata and nuclear data.
module wfn_estimator_run
    use radial_config, only: record_radial_config
    use application_config, only: load_config, cfg_flag, cfg_text
    use run_report, only: terminal_report, stage_configurations, stage_initial_orbitals
    use input_error_handling, only: close_output
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use calculation_input_defaults, only: nondefault_options_flag
    use calculation_file_units, only: summary_output_unit
    use program_banners, only: wfn_estimator_banner, wfn_estimator_startup, estimator_startup_files
    use run_timer, only: begin_run_timer, finish_run_timer
    use wfn_estimator_input, only: load_radial_header
    use calculation_state_files, only: check_orbital_output
    use calculation_state_files, only: state_files, state_name_length, files_for_state

    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants

    use open_summary_file_interface, only: open_summary_file
    use set_hydrogenic_screening_interface, only: set_hydrogenic_screening
    use read_calculation_options_interface, only: read_calculation_options
    use write_input_summary_interface, only: write_input_summary
    use generate_initial_radial_wavefunctions_interface, only: generate_initial_radial_wavefunctions
    use initial_wavefunction_summary, only: write_initial_wavefunction_summary

    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

    use write_initial_radial_wavefunctions_interface, only: write_initial_radial_wavefunctions
    implicit none (type, external)
    private
    public :: start, estimate, orthogonalize_and_write, finish

    type, public :: calculation
        type(state_files) :: calculation_files
        character(state_name_length+1) :: state_name
        integer(int64) :: start_clock_count
        character(:), allocatable :: header_path
        type(terminal_report) :: report
    end type
contains
    subroutine start(job)
        type(calculation), intent(out) :: job
        call load_config("wfn-estimator")
        job%header_path = cfg_text("header")
        call begin_run_timer(job%start_clock_count, "wfn-estimator", banner=wfn_estimator_banner, startup=wfn_estimator_startup, &
            input_files=estimator_startup_files(job%header_path))
        job%state_name = cfg_text("conf")
        nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
        job%calculation_files = files_for_state(job%state_name)
        call check_orbital_output(job%calculation_files%initial_orbitals, writing_initial=.true.)
        if (job%header_path == "") job%header_path = job%calculation_files%header
        block
            ! Local declarations
            character(:), allocatable :: header_basename
            header_basename = job%header_path(scan(job%header_path, "/"//achar(92), back=.true.)+1:)
            if (header_basename == job%calculation_files%initial_orbitals .or. &
                header_basename == job%calculation_files%estimate_summary) error stop "Header uses a reserved output name"
        end block
    end subroutine start

    subroutine estimate(job)
        type(calculation), intent(inout) :: job
        integer :: core_subshell_count
        call initialize_machine_constants
        call initialize_physical_constants
        if (nondefault_options_flag /= 0) call open_summary_file(job%calculation_files%estimate_summary)
        call load_radial_header(job%header_path, core_subshell_count)
        call set_hydrogenic_screening (core_subshell_count)
        call read_calculation_options
        call record_radial_config()
        call job%report%stage(stage_configurations)
        if (nondefault_options_flag /= 0) then
            write (summary_output_unit, "(A)") "wfn-estimator"
            call write_input_summary(summary_output_unit, job%state_name, job%header_path, core_subshell_count)
        end if
        call job%report%stage(stage_initial_orbitals)
        call generate_initial_radial_wavefunctions()
    end subroutine estimate

    subroutine orthogonalize_and_write(job)
        type(calculation), intent(inout) :: job

        call orthogonalize_radial_orbitals
        ! The final table uses orthogonalized orbitals. The binary writer then releases the radial arrays.
        call write_initial_wavefunction_summary(output_unit)
        if (nondefault_options_flag /= 0) then
            write (summary_output_unit, "(a)") ""
            call write_initial_wavefunction_summary(summary_output_unit)
        end if
        call write_initial_radial_wavefunctions(job%calculation_files%initial_orbitals)
        if (nondefault_options_flag /= 0) then
            write (summary_output_unit, "(/,2A)") "Wrote initial wavefunction: ", job%calculation_files%initial_orbitals
            call close_output(summary_output_unit, job%calculation_files%estimate_summary)
        end if
        call job%report%output("Initial orbitals", job%calculation_files%initial_orbitals)
        call job%report%output("Summary", job%calculation_files%estimate_summary, written=nondefault_options_flag /= 0)
    end subroutine orthogonalize_and_write

    subroutine finish(job)
        type(calculation), intent(inout) :: job
        call finish_run_timer(job%start_clock_count)
    end subroutine finish
end module wfn_estimator_run
