! Exercise output limits without generating a large CSF basis or starting MPI.
program terminal_output_probe
    use, intrinsic :: iso_fortran_env, only: int64
    use terminal_output, only: report_pair_counts
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
    use print_scf_results_interface, only: print_scf_results
    implicit none (type, external)
    logical :: selected(18)
    integer :: i

    ! The first sixteen entries take 76 columns including separators. A further
    ! five-character field must move to the next line without losing its sign.
    orbital_count = size(selected)
    orbital_principal_n(1:18) = [(i, i=7,24)]
    orbital_symmetry_labels(1:18) = "p-"
    call print_scf_results()
    selected = .true.
    selected(4) = .false.
    call print_scf_results(selected)
    call report_pair_counts("LBL", huge(0), huge(0), huge(0_int64), "regular_pair_visits", 0_int64)
    call report_pair_counts("RCI", 1, 1, 0_int64, "computed_pairs", huge(0_int64))
end program terminal_output_probe
