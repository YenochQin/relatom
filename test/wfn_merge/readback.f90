! Load both files with the serial production reader. Compare after its usual
! interpolation and normalization, matching by key in a different basis order.
program selection_readback
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use atomic_calculation_state, only: nuclear_charge, speed_of_light_au, working_tolerance
    use debug_output_settings, only: rmcdhf_debug_flags
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n, orbital_energy_parameters
    use radial_grid_setup, only: initialize_radial_grid
    use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunction_format, only: open_wavefunction_input
    use radial_wavefunction_records, only: read_radial_wavefunction_records
    use radial_wavefunctions, only: radial_orbital_set, current_radial_orbitals
    implicit none (type, external)

    type(radial_orbital_set) :: original
    real(real64) :: energy(3)

    rmcdhf_debug_flags = .false.
    nuclear_charge = 20.0_real64
    speed_of_light_au = 137.0_real64
    nuclear_model_parameter_count = 2
    working_tolerance = 1.0e-8_real64
    radial_point_count = 40
    radial_grid_scale = 0.01_real64
    transformed_grid_step = 0.05_real64
    asymptotic_grid_step = 0.0_real64
    call initialize_radial_stencil_weights
    call initialize_radial_grid
    orbital_count = 3
    orbital_kappa(:3) = [-1,2,-3]
    orbital_principal_n(:3) = [7,7,7]
    call read_file("source.wfn")
    original = current_radial_orbitals
    energy = orbital_energy_parameters(:3)
    orbital_principal_n(:3) = [12,12,12]
    call read_file("selected.wfn")
    associate(saved => current_radial_orbitals)
        if (any(transfer(energy,[0_int64]) /= transfer(orbital_energy_parameters(:3),[0_int64]))) error stop "energy"
        if (any(saved%last_grid_index /= original%last_grid_index)) error stop "support"
        if (any(transfer(saved%origin_parameters,[0_int64]) /= transfer(original%origin_parameters,[0_int64]))) &
            error stop "origin"
        if (any(transfer(saved%large_components,[0_int64]) /= transfer(original%large_components,[0_int64]))) error stop "P"
        if (any(transfer(saved%small_components,[0_int64]) /= transfer(original%small_components,[0_int64]))) error stop "Q"
    end associate
contains
    subroutine read_file(path)
        character(*), intent(in) :: path
        integer :: unit, status

        call open_wavefunction_input(unit,path,status)
        if (status /= 0) error stop "open"
        call read_radial_wavefunction_records(unit,status)
        close(unit)
        if (status /= 0) error stop "missing selected key"
    end subroutine
end program selection_readback
