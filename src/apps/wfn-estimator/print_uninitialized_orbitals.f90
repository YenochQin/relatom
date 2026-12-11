! List orbitals that still need radial wavefunctions.
module print_uninitialized_orbitals_interface
    implicit none (type, external)

    private
    public :: print_uninitialized_orbitals
contains
    subroutine print_uninitialized_orbitals(all_initialized)
        ! Module dependencies
        use initial_orbital_selection, only: orbital_initialized
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
        use, intrinsic :: iso_fortran_env, only: output_unit
        implicit none (type, external)

        ! Arguments
        logical, intent(out) :: all_initialized

        ! Local declarations
        integer :: orbital_index, remaining_count
        character(len=12) :: orbital_label
        character(len=:), allocatable :: orbital_label_line

        remaining_count = count(.not. orbital_initialized(:orbital_count))
        all_initialized = remaining_count == 0
        if (all_initialized) return

        write (output_unit, "(/,A,I0,A,I0,A)") "Orbitals still needed (", remaining_count, "/", orbital_count, "):"
        orbital_label_line = ""
        do orbital_index = 1, orbital_count
            if (orbital_initialized(orbital_index)) cycle
            write (orbital_label, "(I0,A)") orbital_principal_n(orbital_index), &
                trim(orbital_symmetry_labels(orbital_index))
            if (len(orbital_label_line) + 1 + len_trim(orbital_label) > 76) then
                write (output_unit, "(2A)") "  ", orbital_label_line
                orbital_label_line = ""
            end if
            if (len(orbital_label_line) > 0) orbital_label_line = orbital_label_line//" "
            orbital_label_line = orbital_label_line//trim(orbital_label)
        end do
        write (output_unit, "(2A)") "  ", orbital_label_line
    end subroutine print_uninitialized_orbitals
end module print_uninitialized_orbitals_interface
