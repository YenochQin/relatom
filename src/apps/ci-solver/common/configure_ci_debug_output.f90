! Set the RCI diagnostics and open the debug stream when requested.
module configure_ci_debug_output_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_ci_debug_output
contains

    subroutine configure_ci_debug_output
        ! Module dependencies
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        implicit none (type, external)
        angular_debug_flags = .false.
        general_debug_flags = .false.

        rmcdhf_debug_flags = .false.

        return
    end subroutine configure_ci_debug_output
end module configure_ci_debug_output_interface
