module write_input_summary_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_input_summary
contains

    ! Write the calculation settings and requested levels to the report.
    subroutine write_input_summary
        ! Module dependencies
        use open_summary_file_interface, only: hyperfine_output_unit
        use calculation_file_units, only: summary_output_unit
        use isotope_properties,        only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment

        implicit none (type, external)
        ! Write nuclear data
        write (summary_output_unit, '("Nuclear spin                        ",es23.15e3," au")') nuclear_spin
        write (summary_output_unit, '("Nuclear magnetic dipole moment      ",es23.15e3," n.m.")') nuclear_magnetic_dipole_moment
        write (summary_output_unit, '("Nuclear electric quadrupole moment  ",es23.15e3," barns")') &
            nuclear_electric_quadrupole_moment
        write (hyperfine_output_unit, '("Nuclear spin                        ",es23.15e3," au")') nuclear_spin
        write (hyperfine_output_unit, '("Nuclear magnetic dipole moment      ",es23.15e3," n.m.")') nuclear_magnetic_dipole_moment
        write (hyperfine_output_unit, '("Nuclear electric quadrupole moment  ",es23.15e3," barns")') &
            nuclear_electric_quadrupole_moment
    end subroutine write_input_summary
end module write_input_summary_interface
