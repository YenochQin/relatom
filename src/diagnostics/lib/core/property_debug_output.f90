! Reset property diagnostics and open formatted debug output when requested.
module property_debug_output
    use debug_selection, only: apply_debug
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_property_debug_output, finish_property_debug
contains

    subroutine configure_property_debug_output(default_file_path)
        use debug_output_settings, only: angular_debug_unit, angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        implicit none (type, external)

        character(*), intent(in) :: default_file_path

        character(:), allocatable :: debug_file_path
        ! Clear all shared debug flags even when the caller uses default settings.
        angular_debug_flags = .false.
        general_debug_flags = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return
        call apply_debug(default_file_path,debug_file_path,angular_debug_unit,v_slot=2)
    end subroutine configure_property_debug_output
    subroutine finish_property_debug(report)
        use run_report, only: terminal_report
        use property_report, only: finish_property_file
        use debug_output_settings, only: angular_debug_unit
        type(terminal_report), intent(inout) :: report

        if (angular_debug_unit /= -1) call finish_property_file(report, "Debug", angular_debug_unit)
    end subroutine
end module property_debug_output
