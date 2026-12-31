! Validate nuclear parameters and create nucleus.nml in the calculation directory.
program nucleus_main
    use application_config, only: load_config, cfg_real
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use nucleus_data_format, only: nucleus_data, nucleus_data_filename, transfer_nucleus_namelist, nucleus_data_error
    use program_banners, only: nucleus_banner, nucleus_startup
    use run_timer, only: begin_run_timer, finish_run_timer
    use run_report, only: terminal_report, stage_input, stage_configurations, stage_output
    implicit none (type, external)

    type(nucleus_data) :: nuclear_parameters
    type(terminal_report) :: report
    integer(int64) :: start_clock_count
    integer :: namelist_unit, namelist_io_status
    character(512) :: namelist_io_message
    character(:), allocatable :: validation_error

    call load_config("nucleus")
    call begin_run_timer (start_clock_count, "nucleus", banner=nucleus_banner, startup=nucleus_startup)
    nuclear_parameters%nuclear_charge = cfg_real("nuclear_charge")
    nuclear_parameters%nuclear_mass_number = cfg_real("nuclear_mass_number")
    ! Point nuclei write zero for both Fermi parameters.
    nuclear_parameters%fermi_diffuseness_fm = 0.0_real64
    nuclear_parameters%fermi_half_density_radius_fm = 0.0_real64
    if (nuclear_parameters%nuclear_mass_number > 0.0_real64) then
        nuclear_parameters%fermi_diffuseness_fm = cfg_real("fermi_diffuseness_fm")
        nuclear_parameters%fermi_half_density_radius_fm = cfg_real("fermi_half_density_radius_fm")
    end if
    nuclear_parameters%nuclear_mass_u = cfg_real("nuclear_mass_u")
    nuclear_parameters%nuclear_spin = cfg_real("nuclear_spin")
    nuclear_parameters%nuclear_magnetic_dipole_moment = cfg_real("nuclear_magnetic_dipole_moment")
    nuclear_parameters%nuclear_electric_quadrupole_moment = cfg_real("nuclear_electric_quadrupole_moment")

    validation_error = nucleus_data_error(nuclear_parameters)
    if (len(validation_error) > 0) call fail(stage_input, validation_error)

    call report%stage(stage_configurations)
    open (newunit=namelist_unit, file=nucleus_data_filename, status="new", action="write", &
        iostat=namelist_io_status, iomsg=namelist_io_message)
    if (namelist_io_status /= 0) call fail(stage_output, "Opening "//nucleus_data_filename//": "//trim(namelist_io_message))
    call transfer_nucleus_namelist(namelist_unit, nuclear_parameters, .true., namelist_io_status, namelist_io_message)
    if (namelist_io_status /= 0) then
        ! Remove the incomplete namelist so the user can retry.
        close (namelist_unit, status="delete")
        call fail(stage_output, "Writing "//nucleus_data_filename//": "//trim(namelist_io_message))
    end if
    close (namelist_unit, iostat=namelist_io_status, iomsg=namelist_io_message)
    if (namelist_io_status /= 0) call fail(stage_output, "Closing "//nucleus_data_filename//": "//trim(namelist_io_message))
    call report%output("Nuclear data", nucleus_data_filename)
    call finish_run_timer (start_clock_count)

contains

    subroutine fail(stage, message)
        character(*), intent(in) :: stage, message

        call report%error(stage, message)
        error stop 1, quiet=.true.
    end subroutine

end program nucleus_main
