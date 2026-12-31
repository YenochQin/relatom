! Calculate electronic Landé factors and anomalous magnetic moment corrections for selected levels.
module gj_run
    use application_config, only: cfg_text, load_config, cfg_flag, cfg_source
    use terminal_output, only: startup_rule
    use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit, output_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs
    use run_report, only: terminal_report, stage_gj
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use program_banners, only: g_factor_banner, g_factor_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use selected_level_indices,          only: active_level_count
    use compute_gj_only_interface, only: compute_gj_only
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use calculation_state_files, only: state_name_length
    use radial_operations, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data
    use csf_basis_loader, only: load_angular_csf_basis
    use machine_constants, only: initialize_machine_constants
    use write_lande_g_factors_interface, only: write_lande_g_factors
    use log_factorial_table, only: initialize_log_factorial_table
    implicit none (type, external)
    private
    public :: start, evaluate, finish

    type, public :: calculation
        type(terminal_report) :: report
        integer :: mixing_file_kind
        character(state_name_length+1) :: state_name
        integer(int64) :: start_clock_count
    end type
contains
    subroutine start(job)
        type(calculation), intent(out) :: job
        call load_config("gj")
        call begin_run_timer (job%start_clock_count, "GJ", log_unit=output_unit, banner=g_factor_banner, &
            defer_rule=.true., startup=g_factor_startup)
        write (output_unit, *) "Output files: name.gj or name.cigj"
        write (output_unit, "(a)") startup_rule
        nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
        job%state_name = cfg_text("conf")
        job%mixing_file_kind = merge(0,1,cfg_source())
    end subroutine start

    subroutine evaluate(job)
        type(calculation), intent(inout) :: job
        type(mixing_file) :: mixing
        integer :: storage_status
        real(real64), pointer :: diagonal_magnetic_elements(:), diagonal_anomalous_elements(:)
        call initialize_machine_constants
        call initialize_physical_constants
        call load_angular_csf_basis(job%state_name)
        call read_nucleus_data(nucleus_data_filename)
        call read_hyperfine_options(job%state_name)
        call read_mixing_blocks(job%state_name, job%mixing_file_kind, mixing)
        call initialize_log_factorial_table
        allocate(diagonal_magnetic_elements(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "GJ: cannot allocate diagonal_magnetic_elements"
        allocate(diagonal_anomalous_elements(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "GJ: cannot allocate diagonal_anomalous_elements"
        call report_property_inputs(job%report, mixing, stage_gj)
        call compute_gj_only(diagonal_magnetic_elements, diagonal_anomalous_elements)
        call write_lande_g_factors(job%state_name, job%mixing_file_kind, diagonal_magnetic_elements, &
            diagonal_anomalous_elements, job%report)
        if (associated(diagonal_magnetic_elements)) then
            deallocate(diagonal_magnetic_elements)
        else
            write(error_unit,'(a)') "GJ: diagonal_magnetic_elements is not allocated"
        end if
        if (associated(diagonal_anomalous_elements)) then
            deallocate(diagonal_anomalous_elements)
        else
            write(error_unit,'(a)') "GJ: diagonal_anomalous_elements is not allocated"
        end if
    end subroutine evaluate

    subroutine finish(job)
        type(calculation), intent(inout) :: job
        call finish_run_timer (job%start_clock_count, log_unit=output_unit)
    end subroutine finish
end module gj_run
