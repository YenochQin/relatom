! Exercise the serial summary writer at the Zn I AS6 matrix dimensions.
program rci_matrix_summary
    use iso_fortran_env, only: int64, real64
    use assemble_ci_matrix_from_restart_interface, only: assemble_ci_matrix_from_restart
    use calculation_file_units, only: summary_output_unit
    use sparse_hamiltonian_storage, only: block_assembly_csf_count, block_stored_element_count
    use eigenstate_expansions, only: hamiltonian_energy_shift, csf_mixing_coefficients
    use atomic_calculation_state, only: hartree_to_ev, hartree_to_wavenumber_cm
    use block_mean_energies, only: mean_energy_by_block
    use level_symmetry_metadata, only: packed_block_symmetries
    use transition_block_indices, only: level_block_indices
    use selected_level_indices, only: active_level_count, active_level_indices
    use orbital_csf_basis, only: csf_count
    use rci_level_energies, only: write_level_energies
    use read_ci_level_selection_interface, only: read_ci_level_selection
    use write_scf_energies_interface, only: write_scf_energies
    implicit none (type, external)

    integer(int64) :: count, reported_count
    integer :: status, high_rows, low_rows
    real(real64), parameter :: energies(*) = [1.0_real64,2.0_real64]
    real(real64) :: density
    character(160) :: line

    block_assembly_csf_count = 158236
    block_stored_element_count = 422373744_int64
    hamiltonian_energy_shift = 0.0_real64
    open(newunit=summary_output_unit, status="scratch", form="formatted")
    call assemble_ci_matrix_from_restart(0, count, 0.0_real64)
    rewind(summary_output_unit)
    read(summary_output_unit, "(a)") line
    read(summary_output_unit, "(a)") line
    read(line(index(line, ":")+1:), *, iostat=status) reported_count
    if (status /= 0) error stop "Unreadable RCI matrix count"
    if (reported_count /= block_stored_element_count .or. count /= reported_count) error stop "Wrong RCI matrix count"
    read(summary_output_unit, "(a)") line
    read(line(index(line, ":")+1:), *) density
    if (.not. (abs(density - 0.033737552425422854_real64) <= 1.e-15_real64)) error stop "Wrong RCI matrix density"
    close(summary_output_unit)

    ! Both applications print block-local root numbers through 4000.
    open(newunit=summary_output_unit,status="scratch",form="formatted")
    hartree_to_ev = 1
    hartree_to_wavenumber_cm = 1
    csf_count = 4000
    active_level_count = 2
    allocate(active_level_indices(2),source=[1,4000])
    allocate(level_block_indices(2),source=1)
    allocate(mean_energy_by_block(1),source=0.0_real64)
    packed_block_symmetries(1) = 1
    allocate(csf_mixing_coefficients(2*csf_count),source=0.0_real64)
    csf_mixing_coefficients([1,2*csf_count]) = 1
    call write_level_energies(0.0_real64,energies,1,1,active_level_indices,2,3)
    call read_ci_level_selection(1,1)
    call write_scf_energies(energies,active_level_indices,2,3)
    rewind(summary_output_unit)
    high_rows = 0
    low_rows = 0
    do
        read(summary_output_unit,"(a)",iostat=status) line
        if (status < 0) exit
        if (status > 0 .or. index(line,"***") /= 0) error stop "unreadable root label"
        if (line(:5) == "4000 ") high_rows = high_rows+1
        if (line(:5) == "  1  ") low_rows = low_rows+1
    end do
    if (high_rows /= 7 .or. low_rows /= 3) error stop "missing or displaced level number"
    close(summary_output_unit)
    deallocate(active_level_indices,level_block_indices,mean_energy_by_block,csf_mixing_coefficients)
end program rci_matrix_summary
