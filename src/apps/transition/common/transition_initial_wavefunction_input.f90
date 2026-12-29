module transition_initial_wavefunction_input
    use input_error_handling, only: fail_file_io, close_output
    implicit none (type, external)

    ! Module interface
    private
    public :: read_initial_radial_wavefunctions
contains

    ! Load initial-state RAD--WFN records by (n, kappa). Copy the P and Q samples in file order.
    subroutine read_initial_radial_wavefunctions(orbital_path, report_progress)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header, read_orbital_metadata, &
            open_wavefunction_input, read_orbital_payload
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use atomic_calculation_state, only: nuclear_charge, speed_of_light_au
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use biorthogonal_orbital_sets, only: initial_orbital_symmetry_labels, initial_orbital_energy_parameters, &
            initial_orbital_origin_exponents, initial_orbital_count, initial_orbital_principal_n, initial_orbital_kappa
        use radial_wavefunctions, only: allocate_radial_orbital_set, initial_radial_orbitals
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer :: wavefunction_input_unit
        character(*), intent(in) :: orbital_path
        logical, intent(in) :: report_progress
        integer :: orbital_index, absolute_kappa, io_status, stored_principal_n, stored_kappa, &
            stored_radial_point_count
        real(real64) :: squared_nuclear_coupling, squared_kappa, stored_orbital_energy, stored_origin_parameter
        real(real64), allocatable :: stored_large_component(:), stored_small_component(:), stored_radial_grid(:)
        type(wavefunction_layout) :: layout
        if (report_progress) write (output_unit, *) "Reading radial wavefunctions for the initial state"
        call open_wavefunction_input(wavefunction_input_unit, orbital_path, io_status)
        if (io_status /= 0) call fail_file_io("Cannot open radial wavefunction",io_status,orbital_path)
        call allocate_radial_orbital_set(initial_radial_orbitals, initial_orbital_count, storage_status)
        if (storage_status /= 0) call fail_file_io("Read radial wavefunction",storage_status,"cannot allocate radial orbital set")
        ! Use |kappa| for the finite-nucleus origin exponent and sqrt(kappa**2 - (Z/c)**2) for a point nucleus.
        squared_nuclear_coupling = nuclear_charge/speed_of_light_au
        squared_nuclear_coupling = squared_nuclear_coupling*squared_nuclear_coupling
        if (report_progress) write (output_unit, "(a,i0,/,a)") "initial_orbital_count = ", initial_orbital_count, &
            "  kappa     n  Symmetry"
        do orbital_index = 1, initial_orbital_count
            if (report_progress) write (output_unit, "(i7,1x,i5,2x,a)") &
                initial_orbital_kappa(orbital_index), initial_orbital_principal_n(orbital_index), &
                    initial_orbital_symmetry_labels(orbital_index)
            initial_orbital_energy_parameters(orbital_index) = -1.0_real64
            absolute_kappa = abs(initial_orbital_kappa(orbital_index))
            if (nuclear_model_parameter_count > 0) then
                initial_orbital_origin_exponents(orbital_index) = real(absolute_kappa, kind=real64)
            else if (nuclear_model_parameter_count == 0) then
                squared_kappa = real(absolute_kappa*absolute_kappa, kind=real64)
                if (squared_kappa >= squared_nuclear_coupling) then
                    initial_orbital_origin_exponents(orbital_index) = sqrt(squared_kappa - squared_nuclear_coupling)
                else
                    write (error_unit, *) "read_initial_radial_wavefunctions: Imaginary gamma parameter"
                    write (error_unit, *) " for ", initial_orbital_principal_n(orbital_index), &
                        initial_orbital_symmetry_labels(orbital_index), &
                        " orbital; the"
                    write (error_unit, *) " point model for the nucleus"
                    write (error_unit, '(1x,a,1x,es0.16e3,a)') " is inappropriate for Z > ", speed_of_light_au, "."
                    call fail_file_io("Read radial wavefunction",1,"Imaginary gamma parameter")
                end if
            end if
        end do
        call read_wavefunction_header(wavefunction_input_unit, layout, io_status)
        if (io_status /= 0) call fail_file_io("Read radial wavefunction",io_status,"Invalid radial wavefunction header")

        do
            call read_orbital_metadata(layout, stored_principal_n, stored_kappa, stored_orbital_energy, &
                stored_radial_point_count, io_status)
            if (is_iostat_end(io_status)) exit
            if (io_status /= 0) call fail_file_io("Read radial wavefunction",io_status,"Invalid orbital metadata")
            allocate(stored_large_component(stored_radial_point_count), &
                stored_small_component(stored_radial_point_count), &
                stored_radial_grid(stored_radial_point_count), stat=storage_status)
            if (storage_status /= 0) call fail_file_io("Read radial wavefunction",storage_status,"cannot allocate orbital samples")
            ! Read the full payload. Copy P and Q at their existing indices for integration on the common grid.
            call read_orbital_payload(layout, stored_origin_parameter, stored_large_component, stored_small_component, &
                stored_radial_grid)

            do orbital_index = 1, initial_orbital_count
                if (stored_principal_n /= initial_orbital_principal_n(orbital_index) .or. &
                    stored_kappa /= initial_orbital_kappa(orbital_index)) cycle
                if (initial_orbital_energy_parameters(orbital_index) >= 0.0_real64) cycle
                if (stored_radial_point_count > max_radial_points) &
                    call fail_file_io("Read radial wavefunction",1,"orbital exceeds radial capacity")
                initial_radial_orbitals%origin_parameters(orbital_index) = stored_origin_parameter
                initial_orbital_energy_parameters(orbital_index) = stored_orbital_energy
                initial_radial_orbitals%last_grid_index(orbital_index) = stored_radial_point_count
                initial_radial_orbitals%large_components(:stored_radial_point_count,orbital_index) = &
                    stored_large_component
                initial_radial_orbitals%small_components(:stored_radial_point_count,orbital_index) = &
                    stored_small_component
            end do
            deallocate(stored_large_component, stored_small_component, stored_radial_grid)
        end do
        call close_output(wavefunction_input_unit,"radial input")
        if (any(initial_radial_orbitals%last_grid_index == 0)) then
            deallocate(initial_radial_orbitals)
            call fail_file_io("Read radial wavefunction",1,"missing required initial-state orbitals")
        end if
        if (report_progress) write (output_unit, *) "Finished reading radial wavefunctions for the initial state."

        return
    end subroutine read_initial_radial_wavefunctions
end module transition_initial_wavefunction_input
