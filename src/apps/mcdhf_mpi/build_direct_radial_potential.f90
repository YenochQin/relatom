! Form the direct contribution to the radial equation of the current orbital.
module build_direct_radial_potential_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_direct_radial_potential
contains

    subroutine build_direct_radial_potential(orbital_index)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: orbital_index_radix
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_potential_state, only: negative_radius_times_potential
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        use scf_radial_potentials, only: orbital_y_potential
        use scf_iteration_state, only: y_potential_coefficient_count, y_potential_coefficients, y_potential_coefficient_labels
        use radial_quadrature_workspace, only: radial_workspace_b
        use mpi_state, only: mpi_process_count
        use hartree_yz_functions, only: evaluate_hartree_yz_functions
        use radial_ascii_plot, only: plot_radial_orbital_ascii
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index

        ! Local constants

        ! Local declarations
        integer :: coefficient_index, packed_coefficient_label, multipole_rank, first_integral_orbital, &
            & second_integral_orbital, complete_output_rows, output_row_count, output_row, first_column_grid_index, &
            & second_column_grid_index, third_column_grid_index
        real(real64) :: direct_coefficient
        ! Debug printout: composition

        if (rmcdhf_debug_flags(29) .or. rmcdhf_debug_flags(30)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/," Direct potential for ",1i2,1a2," orbital :"/,/)') &
                orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index)
        end if
        ! Start the direct radial potential with the nuclear term.

        orbital_y_potential(:radial_point_count) = negative_radius_times_potential(:radial_point_count) / mpi_process_count

        do coefficient_index = 1, y_potential_coefficient_count

            ! Unpack the two orbital indices and multipole rank.
            packed_coefficient_label = y_potential_coefficient_labels(coefficient_index)
            multipole_rank = mod(packed_coefficient_label,orbital_index_radix)
            packed_coefficient_label = packed_coefficient_label/orbital_index_radix
            first_integral_orbital = mod(packed_coefficient_label,orbital_index_radix)
            second_integral_orbital = packed_coefficient_label/orbital_index_radix
            direct_coefficient = y_potential_coefficients(coefficient_index)

            if (rmcdhf_debug_flags(29)) then
                call ensure_debug_output()
                write (angular_debug_unit, '(/,25x,"(",1i2,")"/,1x,es22.14e3,"* Y    (",1i2,1a2,",",1i2,1a2,")")') &
                    multipole_rank, direct_coefficient, orbital_principal_n(first_integral_orbital), &
                        & orbital_symmetry_labels(first_integral_orbital), &
                    & orbital_principal_n(second_integral_orbital)&
                    , orbital_symmetry_labels(second_integral_orbital)
            end if

            call evaluate_hartree_yz_functions (multipole_rank, first_integral_orbital, &
                & second_integral_orbital)                ! Accumulate contributions
            orbital_y_potential(:radial_point_count) = orbital_y_potential(:radial_point_count) - &
                direct_coefficient*radial_workspace_b(:radial_point_count)
        end do

        if (rmcdhf_debug_flags(30)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/,3(" --------- r --------- ------- Y (r) -------"))')
            complete_output_rows = radial_point_count/3
            if (3*complete_output_rows == radial_point_count) then
                output_row_count = complete_output_rows
            else
                output_row_count = complete_output_rows + 1
            end if
            do output_row = 1, output_row_count
                first_column_grid_index = output_row
                second_column_grid_index = first_column_grid_index + output_row_count
                third_column_grid_index = second_column_grid_index + output_row_count
                if (third_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') &
                        radial_grid(first_column_grid_index),orbital_y_potential(first_column_grid_index), &
                            & radial_grid(second_column_grid_index),orbital_y_potential(second_column_grid_index), &
                            & radial_grid(third_column_grid_index), &
                            orbital_y_potential(third_column_grid_index)
                else if (second_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & orbital_y_potential(first_column_grid_index), &
                        radial_grid(second_column_grid_index),orbital_y_potential(second_column_grid_index)
                else
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & orbital_y_potential(first_column_grid_index)
                end if
            end do
            call plot_radial_orbital_ascii (orbital_y_potential, 1.0_real64, orbital_y_potential, 0.0_real64, radial_point_count)
        end if
        return
        return
    end subroutine build_direct_radial_potential
end module build_direct_radial_potential_interface
