! Report the current radial estimates and the method used to initialize each orbital.
module write_initial_wavefunction_summary_interface
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    private
    public :: write_initial_wavefunction_summary
contains
    subroutine write_initial_wavefunction_summary(report_unit)
        ! Module dependencies
        use terminal_output, only: write_line, terminal_columns
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use radial_wavefunctions, only: current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit

        ! Widen only the columns that need scientific notation. Reserve the source
        ! heading on the first line and put longer descriptions below their row.
        integer, parameter :: normal_width(5) = [11, 12, 10, 12, 4]
        character(16) :: cells(5, orbital_count)
        character(12) :: orbital_label
        character(80) :: row
        integer :: widths(5), orbital_index
        logical :: integer_exponents

        integer_exponents = .not. any(abs(orbital_origin_exponents(:orbital_count) - &
            aint(orbital_origin_exponents(:orbital_count))) > 0.0_real64)
        widths = normal_width
        do orbital_index = 1, orbital_count
            associate (values => cells(:,orbital_index))
                values(1) = orbital_number(orbital_energy_parameters(orbital_index), normal_width(1))
                values(2) = orbital_number(current_radial_orbitals%origin_parameters(orbital_index), normal_width(2))
                if (integer_exponents) then
                    write (values(3), "(i0)") nint(orbital_origin_exponents(orbital_index))
                else
                    values(3) = orbital_number(orbital_origin_exponents(orbital_index), normal_width(3))
                end if
                values(4) = orbital_number(integrate_weighted_radial_overlap(orbital_index, orbital_index, 1), normal_width(4))
                write (values(5), "(i0)") current_radial_orbitals%last_grid_index(orbital_index)
                widths = max(widths, len_trim(values))
            end associate
        end do

        row = "Subshell"
        call append_cells(row, widths, [character(16) :: "Binding", "Origin", "Origin", "Mean radius", "grid"])
        call write_line(report_unit, trim(row)//" Initial source")
        row = ""
        call append_cells(row, widths, [character(16) :: "energy", "parameter", "exponent", "(Bohr radii)", ""])
        write (report_unit, "(a)") trim(row)
        do orbital_index = 1, orbital_count
            write (orbital_label, "(i0,a)") orbital_principal_n(orbital_index), trim(orbital_symmetry_labels(orbital_index))
            row = orbital_label
            call append_cells(row, widths, cells(:,orbital_index))
            associate (source => orbital_source_description(orbital_index))
                if (len_trim(row) + 1 + len_trim(source) <= terminal_columns) then
                    write (report_unit, "(3a)") trim(row), " ", trim(source)
                else
                    write (report_unit, "(a)") trim(row)
                    call write_line(report_unit, source)
                end if
            end associate
        end do
    end subroutine write_initial_wavefunction_summary

    subroutine append_cells(row, widths, values)
        character(*), intent(inout) :: row
        integer, intent(in) :: widths(5)
        character(*), intent(in) :: values(5)
        integer :: column, edge

        edge = len("Subshell")
        do column = 1, size(widths)
            edge = edge + 1 + widths(column)
            row(edge-widths(column)+1:edge) = adjustr(values(column)(:widths(column)))
        end do
    end subroutine append_cells

    function orbital_number(value, width) result(text)
        real(real64), intent(in) :: value
        integer, intent(in) :: width
        character(16) :: text

        write (text, "(f16.6)") value
        text = adjustl(text)
        if (len_trim(text) > width .or. (abs(value) > 0.0_real64 .and. &
            (text == "0.000000" .or. text == "-0.000000"))) then
            write (text, "(es0.6e3)") value
        end if
    end function orbital_number
end module write_initial_wavefunction_summary_interface
