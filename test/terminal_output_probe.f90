! Exercise output limits without generating a large CSF basis or starting MPI.
program terminal_output_probe
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use terminal_output, only: report_pair_counts, report_ci_block_start, report_ci_block_end
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels, orbital_energy_parameters
    use scf_iteration_output, only: write_orbital_heading, write_orbital_update, write_average_energy, write_iteration_heading
    use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
    use scf_report, only: report_radial_issue, report_trial_failure
    use radial_status, only: radial_issue
    use radial_wavefunctions, only: current_radial_orbitals, allocate_radial_orbital_set
    use level_symmetry_metadata, only: packed_block_symmetries
    use print_scf_results_interface, only: print_scf_results
    implicit none (type, external)
    logical :: selected(18)
    integer :: i, status

    ! The first sixteen entries take 76 columns including separators. A further
    ! five-character field must move to the next line without losing its sign.
    orbital_count = size(selected)
    orbital_principal_n(1:18) = [(i, i=7,24)]
    orbital_symmetry_labels(1:18) = "p-"
    if (command_argument_count() == 1) then
        radial_solution_methods(4) = 1
        call report_radial_issue(radial_issue("trial", "invalid_norm", 123, 4, 2), 17, 5)
        call report_trial_failure(4, 1)
        call report_trial_failure(4, 2)
        stop
    end if
    call print_scf_results()
    selected = .true.
    selected(4) = .false.
    call print_scf_results(selected)
    call report_pair_counts("LBL", huge(0), huge(0), huge(0_int64), "regular_pair_visits", 0_int64)
    call report_pair_counts("RCI", 1, 1, 0_int64, "computed_pairs", huge(0_int64))

    ! Exercise signed fields at their full width with a relativistic label.
    call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, status)
    if (status /= 0) error stop "Cannot allocate test orbitals"
    orbital_energy_parameters(4) = -0.34242014_real64
    radial_solution_methods(4) = 3
    current_radial_orbitals%origin_parameters(4) = -0.04699_real64
    orbital_self_consistency_errors(4) = 0.0152_real64
    current_radial_orbitals%last_grid_index(4) = 434
    packed_block_symmetries(1) = -2
    call write_average_energy(-5588.4955564_real64,1)
    call write_orbital_heading()
    call write_orbital_update(4, -0.0515_real64, 0.125_real64, 364)
    call write_iteration_heading(4)
    call write_iteration_heading(999)
    call write_iteration_heading(1000)

    call report_ci_block_start(4, 5, "    3-  ", 791144, 3)
    call report_ci_block_end(4, 5, "    3-  ")
    call report_ci_block_start(5, 5, "    4-  ", 810146, 1)
    call report_ci_block_end(5, 5, "    4-  ")
end program terminal_output_probe
