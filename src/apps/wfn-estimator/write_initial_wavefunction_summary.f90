! Report the current radial estimates and the method used to initialize each orbital.
module initial_wavefunction_summary
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    private
    public :: write_initial_wavefunction_summary
contains
    subroutine write_initial_wavefunction_summary(report_unit, final_report)
        ! Module dependencies
        use terminal_output, only: write_line, terminal_columns
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use radial_wavefunctions, only: current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description, orbital_from_file
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit
        logical, intent(in) :: final_report

        ! Widen only the columns that need scientific notation. Reserve the source
        ! heading on the first line and put longer descriptions below their row.
        integer, parameter :: normal_width(5) = [12, 12, 11, 12, 5]
        character(len(orbital_source_description)) :: sources(orbital_count)
        character(16) :: cells(5, orbital_count)
        character(12) :: orbital_label
        character(80) :: row
        integer :: widths(5), orbital_index
        logical :: integer_exponents

        sources = orbital_source_description(:orbital_count)
        if (final_report) then
            call report_source_files(report_unit, sources, orbital_source_description(:orbital_count), &
                orbital_from_file(:orbital_count))
            write (report_unit, "(a)") "Initial orbitals after orthogonalization"
        else
            do orbital_index = 1, orbital_count
                if (.not. orbital_from_file(orbital_index)) cycle
                sources(orbital_index) = sources(orbital_index)(index(sources(orbital_index), "/", back=.true.)+1:)
            end do
        end if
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

        row = "Orb."
        call append_cells(row, widths, [character(16) :: "Binding_(Eh)", "Origin_par.", "Origin_exp.", "<r>_(a0)", "Last"])
        call write_line(report_unit, trim(row)//" Source")
        do orbital_index = 1, orbital_count
            write (orbital_label, "(i0,a)") orbital_principal_n(orbital_index), trim(orbital_symmetry_labels(orbital_index))
            row = orbital_label
            call append_cells(row, widths, cells(:,orbital_index))
            associate (source => sources(orbital_index))
                if (len_trim(row) + 1 + len_trim(source) <= terminal_columns) then
                    call write_line(report_unit, trim(row)//" "//trim(source))
                else
                    write (report_unit, "(a)") trim(row)
                    call write_line(report_unit, source)
                end if
            end associate
        end do
    end subroutine write_initial_wavefunction_summary

    ! Resolve only files still in use after any interactive revisions.
    subroutine report_source_files(report_unit, sources, descriptions, from_file)
        use terminal_output, only: write_line
        integer, intent(in) :: report_unit
        character(*), intent(inout) :: sources(:)
        character(*), intent(in) :: descriptions(:)
        logical, intent(in) :: from_file(:)
        integer :: file_indices(size(sources)), file_count, orbital, file_index, first
        character(24) :: label

        file_count = 0
        do orbital = 1, size(sources)
            if (.not. from_file(orbital)) cycle
            if (any(descriptions(file_indices(:file_count)) == descriptions(orbital))) cycle
            file_count = file_count + 1
            file_indices(file_count) = orbital
        end do
        do file_index = 1, file_count
            orbital = file_indices(file_index)
            label = "source_wfn"
            first = index(descriptions(orbital), "/", back=.true.) + 1
            if (file_count > 1) then
                ! Retain paths to distinguish identical basenames.
                write (label, "(a,i0)") "source_wfn_", file_index
                first = 1
            end if
            call write_line(report_unit, trim(label)//" = "//trim(descriptions(orbital)(first:)))
            where (from_file .and. descriptions == descriptions(orbital)) sources = label
        end do
    end subroutine report_source_files

    subroutine append_cells(row, widths, values)
        character(*), intent(inout) :: row
        integer, intent(in) :: widths(5)
        character(*), intent(in) :: values(5)
        integer :: column, edge

        edge = 5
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
            write (text, "(es16.6e3)") value
            text = adjustl(text)
        end if
    end function orbital_number
end module initial_wavefunction_summary
