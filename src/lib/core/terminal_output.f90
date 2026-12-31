! Terminal reports only. Scientific files retain their own record formats.
module terminal_output
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    implicit none (type, external)
    private
    integer, parameter, public :: terminal_columns = 80
    character(*), parameter, public :: startup_rule = repeat("=", terminal_columns)
    public :: write_field, write_line, report_csf_inputs, report_sorted_coefficients, report_pair_counts
    public :: report_block_sparsity, rank_prefix
    public :: report_mixing_counts, report_mixing_block, report_mixing_heading
    public :: report_ci_block_start, report_ci_block_end
contains
    ! Two spaces, an 18-column label, then the value at column 21.
    subroutine write_field(label, value)
        character(*), intent(in) :: label, value
        integer :: i, columns
        character(*), parameter :: indent = repeat(" ", 20)

        columns = 2
        do i = 1, len_trim(label)
            columns = columns + column_width(iachar(label(i:i)), columns)
        end do
        ! Keep a separator even when the label fills the entire field.
        if (columns >= len(indent)) then
            call write_line(output_unit, "  "//trim(label))
            call write_line(output_unit, indent//value, indent, field=.true.)
        else
            call write_line(output_unit, "  "//trim(label)//repeat(" ", len(indent)-columns)//value, indent, field=.true.)
        end if
    end subroutine

    ! UTF-8 continuation bytes occupy no additional columns.
    pure integer function column_width(byte, columns) result(width)
        integer, intent(in) :: byte, columns

        select case (byte)
        case (9)
            width = 8 - mod(columns, 8)
        case (128:191)
            width = 0
        case (224:)
            width = 2
        case default
            width = 1
        end select
    end function

    ! Prefer complete path components or words. Never drop bytes from long filenames.
    ! Count UTF-8 sequences as one or (conservatively) two columns, keeping them intact.
    subroutine write_line(unit, text, continuation, field)
        integer, intent(in) :: unit
        character(*), intent(in) :: text
        character(*), optional, intent(in) :: continuation
        logical, optional, intent(in) :: field
        logical :: wrap_field
        character(:), allocatable :: prefix
        integer :: first, last, current, columns, boundary, width, byte

        wrap_field = .false.
        if (present(field)) wrap_field = field
        prefix = ""
        first = 1
        last = len_trim(text)
        do while (last - first + 1 + len(prefix) > terminal_columns .or. index(text(first:last), achar(9)) /= 0)
            current = first
            boundary = 0
            columns = len(prefix)
            do while (current <= last)
                byte = iachar(text(current:current))
                width = column_width(byte, columns)
                if (columns + width > terminal_columns) exit
                columns = columns + width
                if ((.not.present(continuation).or.wrap_field).and.text(current:current)=="/") boundary = current
                current = current + 1
                do while (current <= last)
                    byte = iachar(text(current:current))
                    if (byte < 128 .or. byte >= 192) exit
                    current = current + 1
                end do
            end do
            if (current > last) exit
            if (boundary <= first) boundary = index(text(first:current-1), " ", back=.true.) + first - 1
            ! Avoid putting a label on a line of its own for a long filename.
            if (wrap_field.and.first==1.and.present(continuation)) then
                if (boundary<=len(continuation)+1) boundary = current-1
            end if
            if (boundary <= first) boundary = current - 1
            write (unit, "(2a)") prefix, text(first:boundary)
            if (present(continuation)) prefix = continuation
            first = boundary + 1
        end do
        write (unit, "(2a)") prefix, text(first:last)
    end subroutine write_line

    subroutine report_ci_block_start(block_index, block_count, symmetry, csf_count, root_count)
        integer, intent(in) :: block_index, block_count, csf_count, root_count
        character(*), intent(in) :: symmetry
        character(128) :: heading

        write (heading, "(a,i0,a,i0,3a,i0,a,i0)") "==== BEGIN CI block ", block_index, "/", block_count, &
            " | J/parity=", trim(adjustl(symmetry)), " | CSFs=", csf_count, " | roots=", root_count
        write (output_unit, "(a)") ""
        call write_line(output_unit, trim(heading)//" "//repeat("=", max(4, terminal_columns - len_trim(heading) - 1)))
        flush (output_unit)
    end subroutine report_ci_block_start

    subroutine report_ci_block_end(block_index, block_count, symmetry)
        integer, intent(in) :: block_index, block_count
        character(*), intent(in) :: symmetry
        character(128) :: heading

        write (heading, "(a,i0,a,i0,2a)") "---- END CI block ", block_index, "/", block_count, &
            " | J/parity=", trim(adjustl(symmetry))
        call write_line(output_unit, trim(heading)//" "//repeat("-", max(4, terminal_columns - len_trim(heading) - 1)))
        flush (output_unit)
    end subroutine report_ci_block_end

    subroutine report_csf_inputs(unit, descriptor, header)
        integer, intent(in) :: unit
        character(*), intent(in) :: descriptor, header

        call write_line(unit, "  CSF file         "//descriptor)
        call write_line(unit, "  CSF header       "//header)
    end subroutine report_csf_inputs

    subroutine report_mixing_counts(electrons, csfs, orbitals, blocks, orbital_label)
        integer, intent(in) :: electrons, csfs, orbitals, blocks
        character(*), intent(in) :: orbital_label

        write (output_unit, "(2x,a,t23,a,i0)") "electron_count", "= ", electrons, &
            "total_csf_count", "= ", csfs, orbital_label, "= ", orbitals, "block_count", "= ", blocks
    end subroutine report_mixing_counts

    subroutine report_mixing_heading(stored)
        logical, intent(in) :: stored

        write (output_unit, "(a)") ""
        if (stored) then
            write (output_unit, "(a)") "Mixing file blocks"
            write (output_unit, "(3a12,2a7)") "stored_block", "block_csf", "block_ASF", "2J+1", "parity"
        else
            write (output_unit, "(a11,2a12,2a7)") "block", "block_csf", "block_ASF", "2J+1", "parity"
        end if
    end subroutine report_mixing_heading

    subroutine report_mixing_block(block, csfs, levels, degeneracy, parity, stored)
        integer, intent(in) :: block, csfs, levels, degeneracy, parity
        logical, intent(in) :: stored

        if (stored) then
            write (output_unit, "(3i12,2i7)") block, csfs, levels, degeneracy, parity
        else
            write (output_unit, "(i11,2i12,2i7)") block, csfs, levels, degeneracy, parity
        end if
    end subroutine report_mixing_block

    ! Keep each per-rank value identifiable if output from multiple ranks interleaves.
    subroutine report_pair_counts(source, block, rank, reused, other_label, other_count)
        character(*), intent(in) :: source, other_label
        integer, intent(in) :: block, rank
        integer(int64), intent(in) :: reused, other_count

        write (output_unit, "(a,i0,a,i0,2x,a19,1x,a,i0)") source//" block ", block, " rank ", rank, &
            "reused_pairs", "= ", reused, source//" block ", block, " rank ", rank, other_label, "= ", other_count
    end subroutine report_pair_counts

    subroutine report_block_sparsity(block, nonzero_count, csf_count)
        integer, intent(in) :: block, csf_count
        integer(int64), intent(in) :: nonzero_count
        integer :: padding
        character(terminal_columns) :: title

        write (title, "(a,i0,a)") "Block ", block, " completed"
        padding = terminal_columns - len_trim(title) - 2
        write (output_unit, "(a,1x,a,1x,a,/)") repeat("-", padding/2), trim(title), repeat("-", padding-padding/2)
        write (output_unit, "(a)") "density of non-zero elements of H(DC):"
        write (output_unit, "(i0,a,i0)") nonzero_count, " / ", int(csf_count,int64)*(csf_count+1_int64)/2
    end subroutine report_block_sparsity

    subroutine report_sorted_coefficients(block, one_electron, two_electron, groups)
        integer, intent(in) :: block
        integer(int64), intent(in) :: one_electron, two_electron
        integer(int64), optional, intent(in) :: groups(2)

        write (output_unit, "(/,a,i0,a)") "Angular coefficients block ", block, " sorted"
        write (output_unit, "(a,i0)") "one-electron coefficients = ", one_electron, &
            "two-electron coefficients = ", two_electron
        if (present(groups)) write(output_unit, "(a,i0,a,i0)") "Sorted groups (sum over shards): T = ", groups(1), &
            ", V = ", groups(2)
        flush (output_unit)
    end subroutine report_sorted_coefficients

    ! Rank-local files can have identical names in distinct working directories.
    pure function rank_prefix(rank, process_count) result(prefix)
        integer, intent(in) :: rank, process_count
        character(:), allocatable :: prefix
        character(32) :: number

        prefix = ""
        if (process_count <= 1) return
        write (number, "(i0)") rank
        prefix = "Rank "//trim(number)//": "
    end function rank_prefix
end module terminal_output
