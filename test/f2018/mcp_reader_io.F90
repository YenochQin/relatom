! The two orbitals share one T group. Only the unnormalized sum may be cached.
program mcp_reader_io
    use iso_fortran_env, only: real64
    use angular_solver_input, only: angular_input
    use angular_contractions, only: reset_density_epochs, begin_density_epoch, contracted_values
    use orbital_csf_basis, only: orbital_kappa, orbital_two_j
    use fixed_orbital_flags, only: is_orbital_fixed
    use symmetry_block_offsets, only: csf_offsets_by_block
    use scf_iteration_state, only: orbital_occupation_weights, direct_coefficient_capacity, exchange_coefficient_capacity, &
        y_potential_coefficient_capacity, direct_coefficient_count, direct_coefficients, direct_orbital_indices
    use connect_mcp_files_interface, only: connect_mcp_files
    use orbital_potential_coefficients, only: assemble_orbital_potential_coefficients
    implicit none (type, external)
    character(8) :: labels(1)
    integer :: core
    logical :: empty
    character(16) :: scenario

    call get_command_argument(1,scenario)
    empty = scenario == "empty"
    call connect_mcp_files(core,1,labels,"case.spin-angular")
    if (core /= 0 .or. trim(adjustl(labels(1))) /= "0+") error stop "block metadata"
    orbital_kappa(:2) = -1
    orbital_two_j(:2) = 1
    is_orbital_fixed = .false.
    allocate(csf_offsets_by_block(1))
    csf_offsets_by_block = 0
    direct_coefficient_capacity = 0
    exchange_coefficient_capacity = 0
    y_potential_coefficient_capacity = 0
    call reset_density_epochs()
    call begin_density_epoch()
    call check_weight(1,1.0_real64,0.125_real64)
    call check_weight(2,0.5_real64,0.25_real64)
    call check_weight(1,0.25_real64,0.5_real64)
    call reset_density_epochs()
    call angular_input%close()
    print *, "PASS sparse reader input"
contains
    subroutine check_weight(orbital,weight,expected)
        integer, intent(in) :: orbital
        real(real64), intent(in) :: weight,expected
        orbital_occupation_weights(orbital) = weight
        call assemble_orbital_potential_coefficients(.true.,orbital)
        if (empty) then
            if (direct_coefficient_count /= 0) error stop "empty contraction"
            return
        end if
        if (direct_coefficient_count /= 1) error stop "missing T group"
        if (direct_orbital_indices(1) /= 3-orbital) error stop "T partner"
        if (direct_coefficients(1) /= expected) error stop "wrong normalized coefficient"
        if (allocated(contracted_values)) then
            if (contracted_values(1) /= 0.25_real64) error stop "weight leaked into cache"
        end if
    end subroutine
end program
