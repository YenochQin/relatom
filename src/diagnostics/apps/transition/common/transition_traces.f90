module transition_traces
    use application_config, only: cfg_text, cfg_int, cfg_item
    use debug_output_settings, only: angular_debug_unit, angular_debug_flags, rmcdhf_debug_flags
    use input_error_handling, only: open_required_file, close_output
    implicit none (type, external)
    private
    public :: open_traces, close_traces
contains
    subroutine open_traces()
        integer :: i
        if (cfg_int("debug")==0) return
        do i=1,cfg_int("debug")
            select case (cfg_text(cfg_item("debug",i)))
            case ("bessel")
                rmcdhf_debug_flags(16) = .true.
            case ("angular_coefficients")
                angular_debug_flags(2) = .true.
            end select
        end do
        call open_required_file(angular_debug_unit,cfg_text("debug_file",cfg_text("conf")//".transition.dbg"), &
            action="write",status="new")
        if (angular_debug_flags(2)) write(angular_debug_unit,"(a)") "    a     b          r         s  Coefficient"
    end subroutine
    subroutine close_traces()
        if (angular_debug_unit/=-1) call close_output(angular_debug_unit,"Transition diagnostic output")
    end subroutine
end module transition_traces
