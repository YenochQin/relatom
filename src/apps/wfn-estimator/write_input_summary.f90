! Report the inputs used to construct the initial orbitals.
module write_input_summary_interface
    implicit none (type, external)

    private
    public :: write_input_summary
contains
    subroutine write_input_summary(report_unit, state_name, header_path, core_subshell_count)
        ! Module dependencies
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: electron_count, nuclear_charge
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use orbital_csf_basis, only: orbital_count
        use radial_grid_state, only: radial_point_count, radial_grid
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use terminal_output, only: write_line, terminal_columns
        use iso_fortran_env, only: output_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit, core_subshell_count
        character(len=*), intent(in) :: state_name, header_path

        ! The value starts in column 37 after the aligned equals sign and two spaces.
        character(terminal_columns - 36) :: light_speed_text

        if (report_unit /= output_unit) then
            write (report_unit, "(a)") ""
            call write_line(report_unit, "State: "//state_name)
            call write_line(report_unit, "CSF header: "//header_path)
        end if
        write (report_unit, "(/,a,i0,a,i0,a,i0,/)") "Electrons: ", electron_count, &
            " | Orbitals: ", orbital_count, " | Closed-core subshells: ", core_subshell_count
        write (report_unit, "(a,t34,a,f0.6,1x,a)") "Nuclear charge", "=  ", nuclear_charge, &
            merge("Fermi", "Point", nuclear_model_parameter_count == 2)
        if (nuclear_model_parameter_count == 2) then
            write (report_unit, "(a,t34,a,es20.12e3)") "Half-density radius (Bohr radii)", "= ", nuclear_model_parameters(1), &
                "Diffuseness (Bohr radii)", "= ", nuclear_model_parameters(2)
        end if
        write (light_speed_text, "(f44.10)") relativity%speed_of_light_au
        if (index(light_speed_text, "*") /= 0) write (light_speed_text, "(es20.10e3)") relativity%speed_of_light_au
        write (report_unit, "(a,t34,2a)") "Speed of light (atomic units)", "=  ", trim(adjustl(light_speed_text))
        write (report_unit, "(a,t34,a,i0,a)") "Radial grid", "=  ", radial_point_count, " points"
        write (report_unit, "(a,t34,a,es20.12e3,a)") "Outer radius (Bohr radii)", "= ", radial_grid(radial_point_count), "", &
            "radial_grid_scale", "= ", radial_grid_scale, " Bohr radii", &
            "transformed_grid_step", "= ", transformed_grid_step, " (dimensionless)", &
            "asymptotic_grid_step", "= ", asymptotic_grid_step, " Bohr radii"
    end subroutine write_input_summary
end module write_input_summary_interface
