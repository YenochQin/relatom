! Tabulate the Thomas–Fermi potential for initial orbital estimates.
module build_thomas_fermi_potential_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_thomas_fermi_potential
contains

    subroutine build_thomas_fermi_potential
        use thomas_fermi_screening, only: tabulate_potential
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_state, only: radial_point_count, radial_grid
        use radial_potential, only: orbital_y_potential
        use radial_ascii_plot, only: plot_radial_orbital_ascii
        implicit none (type, external)

        ! Local declarations
        integer :: complete_output_rows, output_row_count, output_row
        integer :: first_column_grid_index, second_column_grid_index, third_column_grid_index
        call tabulate_potential()
        if (rmcdhf_debug_flags(26)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/,/," Thomas-Fermi potential"/,/,3(" --------- r --------- ------ -r*V(r) ------"))')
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
                        radial_grid(first_column_grid_index), orbital_y_potential(first_column_grid_index), &
                            & radial_grid(second_column_grid_index), orbital_y_potential(second_column_grid_index), &
                            radial_grid(third_column_grid_index), orbital_y_potential(third_column_grid_index)
                else if (second_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & orbital_y_potential(first_column_grid_index), &
                        radial_grid(second_column_grid_index), orbital_y_potential(second_column_grid_index)
                else
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & orbital_y_potential(first_column_grid_index)
                end if
            end do
            call plot_radial_orbital_ascii (orbital_y_potential, 1.0_real64, orbital_y_potential, 1.0_real64, radial_point_count)
        end if
    end subroutine build_thomas_fermi_potential
end module build_thomas_fermi_potential_interface
