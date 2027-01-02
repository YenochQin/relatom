! No atomic inputs. Exercise the diagonal independently of off-diagonal hits.
program ci_row_contract
    use iso_fortran_env, only: real64
    use ci_hamiltonian_rows, only: finish_diagonal
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices
    use hamiltonian_correction_flags, only: estimate_self_energy, include_normal_mass_shift, include_specific_mass_shift
    use atomic_calculation_state, only: nuclear_mass_in_electron_masses
    use ci_config, only: resolve_ci_mass
    use prepare_correction_integral_tables_interface, only: reset_ci_tables
    use vinti_integral_table, only: vinti_integral_indices, vinti_integral_values, first_vinti_lookup, &
        vinti_integral_count, vinti_integral_capacity
    implicit none (type,external)
    character(32) :: mode
    real(real64) :: inverse_mass

    call get_command_argument(1,mode)
    allocate(hamiltonian_values(3),matrix_partner_indices(3))
    matrix_partner_indices = [1,2,3]
    hamiltonian_values = [1.0_real64,2.0_real64,3.0_real64]
    estimate_self_energy = .true.
    if (mode=="missing") matrix_partner_indices(3) = 2
    if (mode=="duplicate") matrix_partner_indices(2) = 3
    call finish_diagonal(1,3,3,.false.,0.25_real64)
    call finish_diagonal(1,3,3,.true.,0.25_real64)
    if (abs(hamiltonian_values(3)-3.25_real64)>0) error stop "Incorrect self-energy ownership"
    call finish_diagonal(1,1,1,.false.,0.5_real64)
    if (abs(hamiltonian_values(1)-1.5_real64)>0) error stop "Single CSF diagonal"
    estimate_self_energy = .false.
    call finish_diagonal(1,2,2,.false.,1.0_real64)
    if (abs(hamiltonian_values(2)-2.0_real64)>0) error stop "Unexpected self-energy"

    include_normal_mass_shift = .true.
    include_specific_mass_shift = .true.
    nuclear_mass_in_electron_masses = 4.0_real64
    call resolve_ci_mass(.false.,inverse_mass)
    if (abs(inverse_mass-0.25_real64)>0) error stop "Incorrect inverse mass"
    nuclear_mass_in_electron_masses = 0
    call resolve_ci_mass(.false.,inverse_mass)
    if (include_normal_mass_shift.or.include_specific_mass_shift.or.abs(inverse_mass)>0) error stop "Static nucleus"
    allocate(vinti_integral_indices(2),vinti_integral_values(2))
    first_vinti_lookup = .false.
    vinti_integral_count = 1
    vinti_integral_capacity = 2
    call reset_ci_tables()
    if (allocated(vinti_integral_indices).or.allocated(vinti_integral_values).or..not.first_vinti_lookup) &
        error stop "Stale Vinti table"
    if (vinti_integral_count/=0.or.vinti_integral_capacity/=0) error stop "Stale Vinti size"
end program
