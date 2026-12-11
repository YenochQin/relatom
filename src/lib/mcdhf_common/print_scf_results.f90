! Print the loaded subshell labels for interactive orbital selection.
module print_scf_results_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: print_scf_results
contains

    subroutine print_scf_results
        ! Module dependencies
        use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_principal_n, orbital_symmetry_labels
        use, intrinsic :: iso_fortran_env, only: output_unit
        use integer_format, only: format_integer
        implicit none (type, external)

        ! Local declarations
        integer :: record_end, orbital_index, ordered_orbital_index, field_start, text_length
        character :: record*80, number_text*2
        record_end = 0
        do orbital_index = 1, orbital_count
            ordered_orbital_index = orbital_index
            if (record_end > 75) then
                write (output_unit, *) record(1:record_end)
                record_end = 0
            end if
            if (record_end > 0) then
                field_start = record_end + 1
                record_end = field_start
                record(field_start:record_end) = " "
            end if
            field_start = record_end + 1
            call format_integer (orbital_principal_n(ordered_orbital_index), number_text, text_length)
            record_end = field_start + text_length - 1
            record(field_start:record_end) = number_text(1:text_length)
            if (orbital_kappa(ordered_orbital_index) < 0) then
                text_length = 1
            else
                text_length = 2
            end if
            field_start = record_end + 1
            record_end = field_start + text_length - 1
            record(field_start:record_end) = orbital_symmetry_labels(ordered_orbital_index)(1:text_length)
        end do
        if (record_end > 1) write (output_unit, *) record(1:record_end)
        return
    end subroutine print_scf_results
end module print_scf_results_interface
