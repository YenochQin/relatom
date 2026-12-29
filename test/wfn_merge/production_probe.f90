! Compare one selected synthetic merge with the normal serial load, without a solver.
program production_probe
    use iso_fortran_env, only: real64
    use atomic_calculation_state, only: nuclear_charge, speed_of_light_au, working_tolerance
    use debug_output_settings, only: rmcdhf_debug_flags
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n
    use radial_grid_setup, only: initialize_radial_grid
    use radial_grid_state, only: radial_grid_scale, radial_point_count, transformed_grid_step, asymptotic_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunction_format, only: open_wavefunction_input, write_radial_orbitals
    use radial_wavefunction_records, only: read_radial_wavefunction_records
    use radial_orbital_mapping, only: stored_wavefunction, load_stored_wavefunction
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap, radial_pair_overlap
    use cal_constants, only: max_radial_points
    implicit none (type, external)
    type(stored_wavefunction) :: data
    character(:), allocatable :: problem
    integer :: unit,status,i,j
    character(8) :: mode

    rmcdhf_debug_flags = .false.
    nuclear_charge = 48.0_real64
    speed_of_light_au = 137.0_real64
    nuclear_model_parameter_count = 2
    radial_point_count = max_radial_points
    radial_grid_scale = 2.0e-6_real64/nuclear_charge
    transformed_grid_step = 0.05_real64
    call get_command_argument(1,mode)
    if (mode == "point") then
        nuclear_model_parameter_count = 0
        radial_point_count = 220
        radial_grid_scale = exp(-65.0_real64/16)/nuclear_charge
        transformed_grid_step = 0.0625_real64
    end if
    asymptotic_grid_step = 0.0_real64
    working_tolerance = transformed_grid_step**6
    call initialize_radial_stencil_weights
    call initialize_radial_grid
    call load_stored_wavefunction("joint.wfn",data,problem)
    if (allocated(problem)) error stop problem
    orbital_count = size(data%n)
    orbital_kappa(:orbital_count) = data%kappa
    orbital_principal_n(:orbital_count) = data%n
    call open_wavefunction_input(unit,"joint.wfn",status)
    if (status /= 0) error stop "open"
    call read_radial_wavefunction_records(unit,status)
    close(unit)
    if (status /= 0) error stop "production load"
    call write_radial_orbitals("loaded.wfn",exclusive_target=.true.)
    do i = 1, orbital_count
        do j = 1, i
            if (data%kappa(i) /= data%kappa(j)) cycle
            call check_pair(i,j)
        end do
    end do
contains
    subroutine check_pair(a,b)
        use iso_fortran_env, only: int64
        use radial_wavefunctions, only: r => current_radial_orbitals
        integer, intent(in) :: a,b
        real(real64) :: expected,observed

        expected = integrate_weighted_radial_overlap(a,b,0)
        observed = radial_pair_overlap(r,a,r,b)
        if (transfer(expected,0_int64) /= transfer(observed,0_int64)) error stop "quadrature mismatch"
    end subroutine
end program production_probe
