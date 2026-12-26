! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output
        use, intrinsic :: iso_fortran_env, only: output_unit
        use debug_output_settings, only: angular_debug_unit
        use property_debug_output, only: configure_property_debug_output
    use density_parallel, only: radial_density_program_name
        implicit none (type, external)

        call configure_property_debug_output(radial_density_program_name, "rdensity.dbg", output_unit, angular_debug_unit)
    end subroutine configure_debug_output
end module configure_debug_output_interface
