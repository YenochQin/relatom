module biorthogonal_initial_wavefunction_input
    implicit none (type, external)

    ! Module interface
    private
    public :: read_initial_radial_wavefunctions
contains

    ! Match initial-state RAD--WFN records by (n, kappa), then interpolate into kappa-group order.
    subroutine read_initial_radial_wavefunctions(state_name, abort_handler, report_progress)
        use input_error_handling, only: abort_input
        use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header, read_orbital_metadata, &
            open_wavefunction_input, read_orbital_payload
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
        use calculation_state_files, only: orbital_input_path
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_orbitals
        use biorthogonal_orbital_sets, only: max_orbitals, initial_orbital_symmetry_labels, &
            initial_orbital_energy_parameters, initial_orbital_origin_exponents, initial_orbital_count, &
            initial_orbital_principal_n, initial_orbital_kappa
        use atomic_calculation_state,           only: nuclear_charge, speed_of_light_au
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use biorthogonal_subshell_layout,         only: kappa_group_count, initial_orbital_counts_by_group, &
            initial_orbitals_by_group
        use radial_wavefunctions, only: allocate_radial_orbital_set, initial_radial_orbitals

        use interpolate_initial_orbital_interface, only: interpolate_initial_orbital
        implicit none (type, external)
        procedure(abort_input), optional :: abort_handler
        logical, optional, intent(in) :: report_progress
        logical :: report_here
        integer :: storage_status

        ! Arguments and local declarations
        integer :: kappa_group_index, group_orbital_index
        integer :: wavefunction_input_unit
        character(*), intent(in) :: state_name
        integer  :: basis_kappa(max_orbitals), basis_principal_n(max_orbitals)
        integer :: orbital_index, absolute_kappa, io_status, &
            stored_principal_n, stored_kappa, stored_radial_point_count, preceding_group_orbital_count, basis_orbital_index, &
            group_ordered_orbital_index
        real(real64) :: basis_origin_exponents(max_orbitals)
        real(real64) :: squared_nuclear_coupling, squared_kappa, stored_orbital_energy, stored_origin_parameter, interpolated_norm
        real(real64), allocatable :: stored_large_component(:), stored_small_component(:), stored_radial_grid(:)
        character  :: basis_symmetry_labels(max_orbitals)*2
        type(wavefunction_layout) :: layout

        report_here = .true.
        if (present(report_progress)) report_here = report_progress
        if (report_here) write (output_unit, *) "Reading radial wavefunctions for the initial state"
        call open_wavefunction_input(wavefunction_input_unit, orbital_input_path(state_name), io_status)
        if (io_status /= 0) error stop "Cannot open radial wavefunction"
        ! Keep the CSF basis labels while filling the orbitals in group order.
        basis_kappa(:initial_orbital_count) = initial_orbital_kappa(:initial_orbital_count)
        basis_principal_n(:initial_orbital_count) = initial_orbital_principal_n(:initial_orbital_count)
        basis_symmetry_labels(:initial_orbital_count) = initial_orbital_symmetry_labels(:initial_orbital_count)
        call allocate_radial_orbital_set(initial_radial_orbitals, initial_orbital_count, storage_status)
        if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate radial orbital set"

        ! The origin exponent is |kappa| for a finite nucleus and sqrt(kappa**2 - (Z/c)**2) for a point nucleus.
        squared_nuclear_coupling = nuclear_charge/speed_of_light_au
        squared_nuclear_coupling = squared_nuclear_coupling*squared_nuclear_coupling
        do orbital_index = 1, initial_orbital_count
            absolute_kappa = abs(basis_kappa(orbital_index))
            if (nuclear_model_parameter_count /= 0) then
                basis_origin_exponents(orbital_index) = real(absolute_kappa, real64)
                cycle
            end if
            squared_kappa = real(absolute_kappa*absolute_kappa, kind=real64)
            if (squared_kappa >= squared_nuclear_coupling) then
                basis_origin_exponents(orbital_index) = sqrt(squared_kappa - squared_nuclear_coupling)
            else
                write (error_unit, *) "read_initial_radial_wavefunctions: Imaginary gamma parameter"
                write (error_unit, *) " for ", basis_principal_n(orbital_index), basis_symmetry_labels(orbital_index), &
                    " orbital; the"
                write (error_unit, *) " point model for the nucleus"
                write (error_unit, '(1x,a,1x,es0.16e3,a)') " is inappropriate for Z > ", speed_of_light_au, "."
                stop
            end if
        end do
        call read_wavefunction_header(wavefunction_input_unit, layout, io_status)
        if (io_status /= 0) error stop "Invalid radial wavefunction header"

        do
            call read_orbital_metadata(layout, stored_principal_n, stored_kappa, stored_orbital_energy, &
                stored_radial_point_count, io_status)
            if (is_iostat_end(io_status)) exit
            if (io_status /= 0) error stop "Invalid orbital metadata"
            allocate(stored_large_component(stored_radial_point_count), &
                stored_small_component(stored_radial_point_count), &
                stored_radial_grid(stored_radial_point_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate orbital samples"
            call read_orbital_payload(layout, stored_origin_parameter, stored_large_component, stored_small_component, &
                stored_radial_grid)
            ! Store the match at its cumulative position across kappa groups.
            preceding_group_orbital_count = 0
            do kappa_group_index = 1, kappa_group_count
                if (kappa_group_index > 1) preceding_group_orbital_count = initial_orbital_counts_by_group(kappa_group_index- &
                    1) + preceding_group_orbital_count
                do group_orbital_index = 1, initial_orbital_counts_by_group(kappa_group_index)
                    basis_orbital_index = initial_orbitals_by_group(kappa_group_index,group_orbital_index)
                    if (stored_principal_n/=basis_principal_n(basis_orbital_index) .or. &
                        stored_kappa/=basis_kappa(basis_orbital_index)) cycle
                    group_ordered_orbital_index = preceding_group_orbital_count + group_orbital_index
                    initial_orbital_energy_parameters(group_ordered_orbital_index) = stored_orbital_energy
                    initial_orbital_kappa(group_ordered_orbital_index) = basis_kappa(basis_orbital_index)
                    initial_orbital_principal_n(group_ordered_orbital_index) = basis_principal_n(basis_orbital_index)
                    initial_orbital_symmetry_labels(group_ordered_orbital_index) = basis_symmetry_labels(basis_orbital_index)
                    initial_orbital_origin_exponents(group_ordered_orbital_index) = basis_origin_exponents(basis_orbital_index)
                    call interpolate_initial_orbital(stored_large_component, stored_small_component, &
                        stored_radial_grid, group_ordered_orbital_index, interpolated_norm, abort_handler)
                    initial_radial_orbitals%origin_parameters(group_ordered_orbital_index) = &
                        stored_origin_parameter / sqrt(interpolated_norm)
                end do
            end do
            deallocate(stored_large_component, stored_small_component, stored_radial_grid)
        end do
        close(wavefunction_input_unit)
        if (any(initial_radial_orbitals%last_grid_index == 0)) then
            deallocate(initial_radial_orbitals)
            error stop "read_initial_radial_wavefunctions: missing required initial-state orbitals"
        end if
        if (report_here) write (output_unit, *) "Finished reading radial wavefunctions for the initial state."

    end subroutine read_initial_radial_wavefunctions
end module biorthogonal_initial_wavefunction_input
