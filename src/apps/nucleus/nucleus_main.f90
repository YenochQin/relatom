! Validate nuclear parameters and create nucleus.nml in the calculation directory.
program nucleus_main
    use, intrinsic :: iso_fortran_env, only: input_unit, output_unit, int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use nucleus_data_format, only: nucleus_data, nucleus_data_filename, transfer_nucleus_namelist, nucleus_data_error
    use program_banners, only: nucleus_banner, nucleus_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    implicit none (type, external)

    type(nucleus_data) :: nuclear_parameters
    integer(int64) :: start_clock_count
    integer :: namelist_unit, namelist_io_status
    character(512) :: namelist_io_message
    character(:), allocatable :: validation_error

    call begin_run_timer (start_clock_count, "nucleus", banner=nucleus_banner, startup=nucleus_startup)
    nuclear_parameters%nuclear_charge = ask_for_number("nuclear_charge (Z)")
    nuclear_parameters%nuclear_mass_number = ask_for_number("nuclear_mass_number (A, 0 for a point nucleus)")
    ! Point nuclei write zero for both Fermi parameters and skip their prompts.
    nuclear_parameters%fermi_diffuseness_fm = 0.0_real64
    nuclear_parameters%fermi_half_density_radius_fm = 0.0_real64
    if (nuclear_parameters%nuclear_mass_number > 0.0_real64) then
        nuclear_parameters%fermi_diffuseness_fm = ask_for_number("fermi_diffuseness_fm (Fermi a, fm)")
        nuclear_parameters%fermi_half_density_radius_fm = ask_for_number("fermi_half_density_radius_fm (Fermi c, fm)")
    end if
    nuclear_parameters%nuclear_mass_u = ask_for_number("nuclear_mass_u (nucleus mass in u, 0 for a static nucleus)")
    nuclear_parameters%nuclear_spin = ask_for_number("nuclear_spin (I in units of hbar)")
    nuclear_parameters%nuclear_magnetic_dipole_moment = ask_for_number("nuclear_magnetic_dipole_moment (nuclear magnetons)")
    nuclear_parameters%nuclear_electric_quadrupole_moment = ask_for_number("nuclear_electric_quadrupole_moment (barns)")

    validation_error = nucleus_data_error(nuclear_parameters)
    if (len(validation_error) > 0) error stop validation_error

    open (newunit=namelist_unit, file=nucleus_data_filename, status="new", action="write", &
        iostat=namelist_io_status, iomsg=namelist_io_message)
    if (namelist_io_status /= 0) error stop "Opening "//nucleus_data_filename//": "//trim(namelist_io_message)
    call transfer_nucleus_namelist(namelist_unit, nuclear_parameters, .true., namelist_io_status, namelist_io_message)
    if (namelist_io_status /= 0) then
        ! Remove the incomplete namelist so the user can retry.
        close (namelist_unit, status="delete")
        error stop "Writing "//nucleus_data_filename//": "//trim(namelist_io_message)
    end if
    close (namelist_unit, iostat=namelist_io_status, iomsg=namelist_io_message)
    if (namelist_io_status /= 0) error stop "Closing "//nucleus_data_filename//": "//trim(namelist_io_message)
    write (output_unit, "(/,a,/,2x,a)") "[Output]", "Wrote "//nucleus_data_filename//"."
    call finish_run_timer (start_clock_count, "nucleus")

contains

    function ask_for_number(prompt) result(parsed_number)
        character(*), intent(in) :: prompt
        real(real64) :: parsed_number
        integer :: read_status
        character(512) :: input_line

        write (output_unit, "(a)") prompt
        flush (output_unit)
        read (input_unit, "(a)", iostat=read_status) input_line
        if (read_status /= 0) error stop "Missing input for "//prompt
        write (output_unit, "(a)") ""
        ! A null list-directed value leaves the NaN sentinel in place.
        parsed_number = ieee_value(0.0_real64, ieee_quiet_nan)
        read (input_line, *, iostat=read_status) parsed_number
        if (read_status /= 0 .or. .not. ieee_is_finite(parsed_number)) error stop "Expected a finite number for "//prompt
    end function ask_for_number
end program nucleus_main
