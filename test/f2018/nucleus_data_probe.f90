program nucleus_data_probe
    use nucleus_data_input, only: read_nucleus_data
    use atomic_calculation_state, only: nuclear_charge, nuclear_mass_in_electron_masses
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
    use isotope_properties, only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
    implicit none (type, external)
    integer :: path_length, i, unit, status
    character(:), allocatable :: path
    character(16) :: mode

    call get_command_argument(1, length=path_length)
    allocate(character(path_length) :: path)
    call get_command_argument(1, path)
    call get_command_argument(2, mode)
    if (mode == "exhaust") then
        ! The test process has a soft limit of at most 64 file descriptors.
        do i = 1, 64
            open(newunit=unit, status="scratch", iostat=status)
            if (status /= 0) exit
        end do
        if (status == 0) error stop "failed to exhaust file descriptors"
    end if

    call read_nucleus_data(path)
    write (*, '(i0,7(1x,es24.16e3))') nuclear_model_parameter_count, nuclear_charge, nuclear_mass_in_electron_masses, &
        nuclear_model_parameters, nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
end program nucleus_data_probe
