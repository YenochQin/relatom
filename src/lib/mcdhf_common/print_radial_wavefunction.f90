module print_radial_wavefunction_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: print_radial_wavefunction
contains

    ! A positive orbital index prints that orbital. Zero prints the grid and all loaded radial orbitals.
    subroutine print_radial_wavefunction(orbital_index)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_radial_points
        use atomic_calculation_state, only: max_radial_points, nuclear_charge, speed_of_light_au
        use radial_grid_state, only: radial_grid
        use radial_dirac_workspace, only: max_radial_points, trial_orbital_last_grid_index, trial_large_component, &
            trial_small_component
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_ascii_plot, only: plot_radial_orbital_ascii
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index

        ! Local declarations
        integer :: half_grid_point_count, row_count, printed_row_index, first_grid_index, second_grid_index, &
            printed_orbital_index, orbital_grid_point_count
        real(real64) :: cbz

        cbz = speed_of_light_au/nuclear_charge
        if (orbital_index > 0) then
            ! Mode (1)
            call ensure_debug_output()
            write (angular_debug_unit, '("1",1i2,1a2," orbital:"/,2(" --------- r --------- ------- P (r) -------",&
                &" ------- Q (r) -------"))') orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index)
            half_grid_point_count = trial_orbital_last_grid_index/2
            if (2*half_grid_point_count == trial_orbital_last_grid_index) then
                row_count = half_grid_point_count
            else
                row_count = half_grid_point_count + 1
            end if
            do printed_row_index = 1, row_count
                first_grid_index = printed_row_index
                second_grid_index = first_grid_index + row_count
                if (second_grid_index <= trial_orbital_last_grid_index) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_grid_index), &
                        trial_large_component(first_grid_index), &
                        trial_small_component(first_grid_index), radial_grid(second_grid_index), trial_large_component( &
                        & second_grid_index), trial_small_component(second_grid_index)
                else if (first_grid_index <= trial_orbital_last_grid_index) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_grid_index), &
                        trial_large_component(first_grid_index), &
                        trial_small_component(first_grid_index)
                end if
            end do
            call plot_radial_orbital_ascii (trial_large_component, 1.0_real64, trial_small_component, cbz, &
                trial_orbital_last_grid_index)
        else
            ! Mode (2)
            do printed_orbital_index = 1, orbital_count
                call ensure_debug_output()
                write (angular_debug_unit, '("1",1i2,1a2," orbital:"/,2(" --------- r --------- ------- P (r) -------",&
                    &" ------- Q (r) -------"))') orbital_principal_n(printed_orbital_index), &
                        orbital_symmetry_labels(printed_orbital_index)
                orbital_grid_point_count = orbitals%last_grid_index(printed_orbital_index)
                half_grid_point_count = orbital_grid_point_count/2
                if (2*half_grid_point_count == orbital_grid_point_count) then
                    row_count = half_grid_point_count
                else
                    row_count = half_grid_point_count + 1
                end if
                do printed_row_index = 1, row_count
                    first_grid_index = printed_row_index
                    second_grid_index = first_grid_index + row_count
                    if (second_grid_index <= orbital_grid_point_count) then
                        call ensure_debug_output()
                        write (angular_debug_unit, '(6(1x,1es22.14e3))') &
                            radial_grid(first_grid_index), orbitals%large_components(first_grid_index,printed_orbital_index), &
                                orbitals%small_components(first_grid_index,printed_orbital_index), &
                            & radial_grid(second_grid_index), orbitals%large_components(second_grid_index,&
                            printed_orbital_index), orbitals%small_components(second_grid_index,printed_orbital_index)
                    else if (first_grid_index <= orbital_grid_point_count) then
                        call ensure_debug_output()
                        write (angular_debug_unit, '(6(1x,1es22.14e3))') &
                            radial_grid(first_grid_index), orbitals%large_components(first_grid_index,printed_orbital_index), &
                                orbitals%small_components(first_grid_index,printed_orbital_index)
                    end if
                end do
                call plot_radial_orbital_ascii (orbitals%large_components(:max_radial_points,printed_orbital_index), 1.0_real64, &
                    & orbitals%small_components(:max_radial_points,printed_orbital_index), cbz, &
                        orbitals%last_grid_index(printed_orbital_index))
            end do
        end if
        return
        return
    end subroutine print_radial_wavefunction
end module print_radial_wavefunction_interface
