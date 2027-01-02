program nucleus_data_mpi_probe
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use mpi_f08, only: mpi_bcast, mpi_integer8
    use fermi_nucleus, only: fermi_profile_t, fermi_profile
    use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
    use nuclear_potential_state, only: negative_radius_times_potential
    use radial_grid_state, only: radial_point_count, radial_grid
    use mpi_f08, only: mpi_comm_rank, mpi_comm_world, mpi_finalize, mpi_init
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use mpi_state, only: mpi_rank
    use atomic_calculation_state, only: nuclear_charge, nuclear_mass_in_electron_masses
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
    use isotope_properties, only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
    implicit none (type, external)
    integer :: path_length
    type(fermi_profile_t) :: profile
    real(real64) :: six, correction, normalization, density_factor
    integer(int64) :: local(9), reference(9)
    character(:), allocatable :: path

    call mpi_init()
    call mpi_comm_rank(mpi_comm_world, mpi_rank)
    call get_command_argument(1, length=path_length)
    allocate(character(path_length) :: path)
    call get_command_argument(1, path)
    ! Workers are deliberately given a path that does not exist.
    if (mpi_rank /= 0) path = path//".worker"
    call read_mpi_nucleus_data(path)
    radial_point_count = 3
    radial_grid(:3) = [0.0_real64, 1.0e-5_real64, 1.0e-3_real64]
    call calculate_nuclear_coulomb_potential()
    normalization = 1.0_real64
    density_factor = 1.0_real64
    if (nuclear_model_parameter_count == 2) then
        profile = fermi_profile(nuclear_model_parameters(1), nuclear_model_parameters(2))
        call profile%potential_normalization(six,correction,normalization)
        density_factor = profile%density_normalization()
    end if
    local = transfer([nuclear_charge, nuclear_mass_in_electron_masses, nuclear_model_parameters, &
        normalization, density_factor, negative_radius_times_potential(:3)], [0_int64])
    reference = local
    call mpi_bcast(reference,size(reference),mpi_integer8,0,mpi_comm_world)
    if (any(reference /= local)) error stop "nuclear input or potential differs across ranks"
    write (*, '(2(i0,1x),7(1x,es24.16e3))') mpi_rank, nuclear_model_parameter_count, nuclear_charge, &
        nuclear_mass_in_electron_masses, nuclear_model_parameters, nuclear_spin, nuclear_magnetic_dipole_moment, &
        nuclear_electric_quadrupole_moment
    call mpi_finalize()
end program nucleus_data_mpi_probe
