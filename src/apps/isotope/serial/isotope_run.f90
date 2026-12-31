! Calculate the electronic mass-shift and field-shift factors used in isotope shifts.
module isotope_run
    use application_config, only: cfg_text, load_config, cfg_flag, cfg_source
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_file
    use run_report, only: terminal_report, stage_isotope
    use calculation_file_units, only: summary_output_unit
    use open_isotope_shift_angular_cache_interface, only: published_cache_path
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use program_banners, only: isotope_shift_banner, isotope_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use calculation_state_files, only: state_name_length
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data
    use open_summary_file_interface, only: open_summary_file
    use csf_basis_loader, only: load_angular_csf_basis
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use log_factorial_table, only: initialize_log_factorial_table
    use calculate_isotope_shifts_interface, only: calculate_isotope_shifts
    use prepare_isotope_calculation_interface, only: prepare_isotope_calculation
    implicit none (type, external)
    private
    public :: start, evaluate, finish

    type, public :: calculation
        type(terminal_report) :: report
        character(state_name_length+1) :: state_name
        integer :: mixing_file_kind
        integer(int64) :: start_clock_count
    end type
contains
    subroutine start(job)
        type(calculation), intent(out) :: job
        call load_config("isotope")
        call begin_run_timer (job%start_clock_count, "isotope_main", log_unit=output_unit, banner=isotope_shift_banner, &
            startup=isotope_startup)
        ! Matrix elements smaller than CUTOFF are not accumulated
        nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
        job%state_name = cfg_text("conf")
        job%mixing_file_kind = merge(0,1,cfg_source())
    end subroutine start

    subroutine evaluate(job)
        type(calculation), intent(inout) :: job
        type(mixing_file) :: mixing
        logical :: higher_order
        call initialize_machine_constants
        ! Initialize physical constants.
        call initialize_physical_constants
        ! Load the configuration state functions from the descriptor pair.
        call load_angular_csf_basis(job%state_name)
        ! Prepare the radial grid and load the orbitals.
        call read_nucleus_data(nucleus_data_filename)
        call prepare_isotope_calculation(job%state_name)
        ! Read the selected mixing coefficients.

        call read_mixing_blocks(job%state_name, job%mixing_file_kind, mixing)
        call open_summary_file(job%state_name,job%mixing_file_kind)
        ! Initialize the log-factorial table for angular algebra.
        call initialize_log_factorial_table
        ! Proceed with the RIS calculation
        higher_order = cfg_flag("higher_order_field_shift")
        call report_property_inputs(job%report, mixing, stage_isotope, &
            higher_order=higher_order)
        call calculate_isotope_shifts(job%state_name, higher_order)

        call finish_property_file(job%report, "Isotope shifts", summary_output_unit)
        call job%report%output("One-body cache", published_cache_path(1))
        call job%report%output("Two-body cache", published_cache_path(2))
    end subroutine evaluate

    subroutine finish(job)
        type(calculation), intent(inout) :: job
        call finish_run_timer (job%start_clock_count, log_unit=output_unit)
    end subroutine finish
end module isotope_run
