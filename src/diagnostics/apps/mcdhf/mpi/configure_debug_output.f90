! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    use debug_selection, only: apply_debug
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output(debug_file_path)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        implicit none (type, external)

        ! Arguments
        character(len=*) , intent(in) :: debug_file_path

        character(:), allocatable :: file_path
        angular_debug_flags = .false.
        general_debug_flags = .false.

        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return
        call apply_debug(debug_file_path,file_path,angular_debug_unit)
    end subroutine configure_debug_output
end module configure_debug_output_interface
