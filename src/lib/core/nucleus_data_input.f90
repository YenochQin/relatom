! Read validated nuclear parameters and convert them to the shared calculation units.
module nucleus_data_input
    use, intrinsic :: iso_fortran_env, only: real64
    use nucleus_data_format, only: nucleus_data, transfer_nucleus_namelist, nucleus_data_error
    use input_error_handling, only: abort_input, fail_input_io
    implicit none (type, external)

    private
    public :: load_nucleus_data, read_nucleus_data

contains

    subroutine read_nucleus_data(nucleus_file_path, abort_handler)
        use radial_grid_factors, only: invalidate_nuclear_potential
        use atomic_calculation_state, only: nuclear_mass_in_electron_masses, nuclear_charge
        use atomic_unit_conversions, only: femtometer_to_bohr, mass_u_to_electron_masses
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use isotope_properties, only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
        character(*), intent(in) :: nucleus_file_path
        procedure(abort_input), optional :: abort_handler
        type(nucleus_data) :: nuclear_parameters

        call load_nucleus_data(nucleus_file_path, nuclear_parameters, abort_handler)
        call invalidate_nuclear_potential()
        nuclear_charge = nuclear_parameters%nuclear_charge
        ! Preserve zero as the static-nucleus selection. Convert positive masses from u to electron masses.
        nuclear_mass_in_electron_masses = 0.0_real64
        if (nuclear_parameters%nuclear_mass_u /= 0.0_real64) nuclear_mass_in_electron_masses = &
            mass_u_to_electron_masses(nuclear_parameters%nuclear_mass_u)
        nuclear_spin = nuclear_parameters%nuclear_spin
        nuclear_magnetic_dipole_moment = nuclear_parameters%nuclear_magnetic_dipole_moment
        nuclear_electric_quadrupole_moment = nuclear_parameters%nuclear_electric_quadrupole_moment

        nuclear_model_parameter_count = 0
        nuclear_model_parameters = 0.0_real64
        if (nuclear_parameters%nuclear_mass_number /= 0.0_real64) then
            ! The finite-nucleus state stores the half-density radius followed by the diffuseness, in Bohr.
            nuclear_model_parameter_count = 2
            nuclear_model_parameters = [nuclear_parameters%fermi_half_density_radius_fm, &
                nuclear_parameters%fermi_diffuseness_fm]*femtometer_to_bohr
        end if
    end subroutine read_nucleus_data

    subroutine load_nucleus_data(nucleus_file_path, nuclear_parameters, abort_handler)
        use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value
        character(*), intent(in) :: nucleus_file_path
        type(nucleus_data), intent(out) :: nuclear_parameters
        procedure(abort_input), optional :: abort_handler

        integer :: nucleus_input_unit, io_status
        real(real64) :: missing_field_sentinel
        character(512) :: io_message
        character(:), allocatable :: validation_error

        open (newunit=nucleus_input_unit, file=nucleus_file_path, status="old", action="read", &
            iostat=io_status, iomsg=io_message)
        if (io_status /= 0) call fail_input_io(io_status, -1, &
            "Opening nucleus data file: "//trim(nucleus_file_path)//": "//trim(io_message), abort_handler)

        ! Missing fields retain their initial values. Zero defaults are valid for the two point-nucleus Fermi fields.
        missing_field_sentinel = ieee_value(0.0_real64, ieee_quiet_nan)
        nuclear_parameters = nucleus_data(missing_field_sentinel, missing_field_sentinel, 0.0_real64, 0.0_real64, &
            missing_field_sentinel, missing_field_sentinel, missing_field_sentinel, missing_field_sentinel)
        call transfer_nucleus_namelist(nucleus_input_unit, nuclear_parameters, .false., io_status, io_message)
        if (io_status /= 0) call fail_input_io(io_status, nucleus_input_unit, &
            "Reading &isodata NAMELIST: "//trim(io_message), abort_handler)
        validation_error = nucleus_data_error(nuclear_parameters)
        if (len(validation_error) > 0) call fail_input_io(0, nucleus_input_unit, validation_error, abort_handler)

        close (nucleus_input_unit, iostat=io_status)
        if (io_status /= 0) call fail_input_io(io_status, nucleus_input_unit, &
            "Closing nucleus data file: "//trim(nucleus_file_path), abort_handler)
    end subroutine load_nucleus_data
end module nucleus_data_input
