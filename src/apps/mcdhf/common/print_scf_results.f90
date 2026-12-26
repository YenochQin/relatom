! Print the loaded subshell labels for interactive orbital selection.
module print_scf_results_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: print_scf_results
contains

    subroutine print_scf_results(selected)
        use, intrinsic :: iso_fortran_env, only: output_unit
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
        use terminal_output, only: terminal_columns
        logical, optional, intent(in) :: selected(:)
        character(terminal_columns) :: record
        character(16) :: orbital_label
        integer :: orbital_index, record_end, label_length

        record_end = 0
        do orbital_index = 1, orbital_count
            if (present(selected)) then
                if (.not. selected(orbital_index)) cycle
            end if
            write (orbital_label, "(i0,a)") orbital_principal_n(orbital_index), trim(orbital_symmetry_labels(orbital_index))
            label_length = len_trim(orbital_label)
            ! Break before adding the separator and the whole next subshell label.
            if (record_end + 1 + label_length > len(record)) then
                write (output_unit, "(a)") record(:record_end)
                record_end = 0
            end if
            if (record_end > 0) then
                record_end = record_end + 1
                record(record_end:record_end) = " "
            end if
            record(record_end+1:record_end+label_length) = orbital_label(:label_length)
            record_end = record_end + label_length
        end do
        if (record_end > 0) write (output_unit, "(a)") record(:record_end)
    end subroutine print_scf_results
end module print_scf_results_interface
