! Read existing radial orbitals as initial estimates on the current grid.
module estimate_from_saved_orbitals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_from_saved_orbitals
contains

    subroutine estimate_from_saved_orbitals(matched_orbital_indices, matched_subshell_count, saved_wavefunction_path)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header, read_orbital_metadata, &
            open_wavefunction_input, read_orbital_payload
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use debug_output_settings, only: rmcdhf_debug_flags
        use input_error_handling, only: fail_input_io
        use initial_orbital_selection, only: max_orbitals, orbital_initialized
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_principal_n, orbital_kappa, orbital_symmetry_labels
        use radial_grid_state, only: radial_grid, radial_point_count
        use radial_wavefunctions, only: current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description, orbital_from_file
        use radial_orbital_interpolation, only: interpolate_radial_orbital
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer :: wavefunction_input_unit
        integer , intent(in) :: matched_subshell_count
        character, intent(in) :: saved_wavefunction_path*(*)
        integer , intent(in) :: matched_orbital_indices(max_orbitals)
        integer :: open_status, io_status, saved_principal_n, saved_kappa, saved_grid_point_count, matched_subshell_index, &
            & orbital_index
        real(real64) :: saved_orbital_energy_parameter, interpolated_norm_squared
        real(real64), pointer :: saved_large_component(:), saved_small_component(:), saved_radial_grid(:)
        type(wavefunction_layout) :: saved_wavefunction_layout

        call open_wavefunction_input(wavefunction_input_unit, saved_wavefunction_path, open_status)
        if (open_status /= 0) error stop "Cannot open radial wavefunction: "//trim(saved_wavefunction_path)
        call read_wavefunction_header(wavefunction_input_unit, saved_wavefunction_layout, io_status)
        if (io_status /= 0) call fail_input_io(io_status, wavefunction_input_unit, "Invalid radial wavefunction header")
        if (rmcdhf_debug_flags(3)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A,1X,A25,1X,A25)') &
                "Orbital", "orbital_energy_parameters", "interpolated_norm_squared"
        end if
        do
            call read_orbital_metadata(saved_wavefunction_layout, saved_principal_n, saved_kappa, &
                saved_orbital_energy_parameter, saved_grid_point_count, io_status)
            if (is_iostat_end(io_status)) exit
            if (io_status /= 0) call fail_input_io(io_status, wavefunction_input_unit, "Invalid orbital metadata")
            ! Match selected, uninitialized orbitals by (n, kappa) before reading and interpolating the radial samples.
            do matched_subshell_index = 1, matched_subshell_count
                orbital_index = matched_orbital_indices(matched_subshell_index)
                if (.not.(.not.orbital_initialized(orbital_index) .and. &
                    orbital_principal_n(orbital_index)==saved_principal_n .and. &
                    & orbital_kappa(orbital_index)==saved_kappa)) &
                    cycle
                if (saved_grid_point_count < 2) call fail_input_io(0, wavefunction_input_unit, "Too few radial points")
                if (.not.ieee_is_finite(saved_orbital_energy_parameter)) &
                    call fail_input_io(0, wavefunction_input_unit, "Invalid orbital metadata: nonfinite energy")
                allocate(saved_large_component(saved_grid_point_count), stat=storage_status)
                if (storage_status /= 0) error stop "estimate_from_saved_orbitals: cannot allocate saved_large_component"
                allocate(saved_small_component(saved_grid_point_count), stat=storage_status)
                if (storage_status /= 0) error stop "estimate_from_saved_orbitals: cannot allocate saved_small_component"
                allocate(saved_radial_grid(saved_grid_point_count), stat=storage_status)
                if (storage_status /= 0) error stop "estimate_from_saved_orbitals: cannot allocate saved_radial_grid"
                call read_orbital_payload(saved_wavefunction_layout, current_radial_orbitals%origin_parameters(orbital_index), &
                    saved_large_component, saved_small_component, saved_radial_grid)
                if (.not.all(ieee_is_finite(saved_radial_grid))) &
                    call fail_input_io(0, wavefunction_input_unit, "Nonfinite saved radial grid")
                if (saved_radial_grid(1) < 0.0_real64 .or. &
                    any(saved_radial_grid(2:) <= saved_radial_grid(:saved_grid_point_count-1))) &
                    call fail_input_io(0, wavefunction_input_unit, "Saved radial grid must be nonnegative and strictly increasing")
                if (radial_point_count < 3 .or. saved_radial_grid(saved_grid_point_count) < radial_grid(3)) &
                    call fail_input_io(0, wavefunction_input_unit, "Saved radial table covers too few active grid points")
                if (saved_radial_grid(saved_grid_point_count) > radial_grid(radial_point_count)) &
                    call fail_input_io(0, wavefunction_input_unit, "Saved radial table extends beyond the active grid")
                if (.not. all(ieee_is_finite(saved_large_component)) .or. &
                    .not. all(ieee_is_finite(saved_small_component)) .or. &
                    .not. ieee_is_finite(current_radial_orbitals%origin_parameters(orbital_index))) &
                    call fail_input_io(0, wavefunction_input_unit, "Nonfinite saved radial orbital")
                orbital_energy_parameters(orbital_index) = saved_orbital_energy_parameter
                call interpolate_radial_orbital (saved_large_component, saved_small_component, saved_radial_grid, &
                    orbital_index, interpolated_norm_squared)
                if (rmcdhf_debug_flags(3)) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(3x,i2,a2,1x,es25.15e3,1x,es25.15e3)') &
                        orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                        & orbital_energy_parameters(orbital_index), interpolated_norm_squared
                end if
                if (associated(saved_large_component)) then
                    deallocate(saved_large_component)
                else
                    write(error_unit,'(a)') "estimate_from_saved_orbitals: saved_large_component is not allocated"
                end if
                if (associated(saved_small_component)) then
                    deallocate(saved_small_component)
                else
                    write(error_unit,'(a)') "estimate_from_saved_orbitals: saved_small_component is not allocated"
                end if
                if (associated(saved_radial_grid)) then
                    deallocate(saved_radial_grid)
                else
                    write(error_unit,'(a)') "estimate_from_saved_orbitals: saved_radial_grid is not allocated"
                end if
                orbital_initialized(orbital_index) = .true.
                orbital_from_file(orbital_index) = .true.
                orbital_source_description(orbital_index) = saved_wavefunction_path
                exit
            end do
        end do
        if (rmcdhf_debug_flags(3)) then
            call ensure_debug_output()
            write (angular_debug_unit, *) " orbitals renormalised;"
        end if
        close(wavefunction_input_unit)
        return
        return
    end subroutine estimate_from_saved_orbitals
end module estimate_from_saved_orbitals_interface
