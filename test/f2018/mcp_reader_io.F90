! The two orbitals share one T group. Only the unnormalized sum may be cached.
program mcp_reader_io
    use iso_fortran_env, only: real64, int64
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
    character(8) :: labels(2)
    integer :: core, blocks
    logical :: empty
    character(16) :: scenario

    call get_command_argument(1,scenario)
    empty = scenario == "empty"
    blocks = merge(2,1,scenario == "quartet")
    call connect_mcp_files(core,blocks,labels(:blocks),"case.spin-angular")
    if (core /= 0 .or. trim(adjustl(labels(1))) /= "0+") error stop "block metadata"
    call angular_input%preload()
    if (angular_input%file%unit /= -1) error stop "serial input still open"
    orbital_kappa(:3) = -1
    orbital_two_j(:3) = 1
    is_orbital_fixed = .false.
    allocate(csf_offsets_by_block(blocks))
    csf_offsets_by_block = 0
    direct_coefficient_capacity = 0
    exchange_coefficient_capacity = 0
    y_potential_coefficient_capacity = 0
    call reset_density_epochs()
    call begin_density_epoch()
    if (scenario == "quartet") then
        call report_quartet()
        call reset_density_epochs()
        call angular_input%close()
        stop
    end if
    call check_weight(1,1.0_real64,0.125_real64)
    call check_weight(2,0.5_real64,0.25_real64)
    call check_weight(1,0.25_real64,0.5_real64)
    if (scenario == "paths") call check_paths()
    call reset_density_epochs()
    call angular_input%close()
    print *, "PASS sparse reader input"
contains
    subroutine report_quartet()
        use scf_iteration_state, only: exchange_coefficient_count, exchange_coefficient_labels, exchange_coefficients, &
            y_potential_coefficient_count, y_potential_coefficient_labels, y_potential_coefficients
        integer :: i, target
        character(*), parameter :: fmt = '(a,2(1x,i0),1x,es24.16)'
        csf_offsets_by_block(2) = 2
        orbital_occupation_weights(:3) = 1.0_real64
        do target = 1, 3
            call assemble_orbital_potential_coefficients(.true.,target)
            do i = 1, exchange_coefficient_count
                if (exchange_coefficients(i) == 0.0_real64) cycle
                print fmt, "X", target, exchange_coefficient_labels(i), exchange_coefficients(i)
            end do
            do i = 1, y_potential_coefficient_count
                if (y_potential_coefficients(i) == 0.0_real64) cycle
                print fmt, "Y", target, y_potential_coefficient_labels(i), y_potential_coefficients(i)
            end do
        end do
    end subroutine

    subroutine check_paths()
        use angular_contractions, only: release_contractions, table_bytes, on_demand, density_peak_bytes
        use contraction_budget, only: cache_requirements, measure_cache, apply_cache_grant
        use angular_group_operations, only: add_angular_matrix
        use serial_angular_profile, only: profile_channel
        use solver_profile, only: solver_now
        use orbital_multiplier, only: varied_pair_multiplier
        use relativistic_parameters, only: initialize_relativity
        use radial_wavefunctions, only: current_radial_orbitals, allocate_radial_orbital_set
        use radial_grid_state, only: radial_derivative_over_radius
        use radial_quadrature_workspace, only: integration_last_index
        type(cache_requirements) :: needs
        integer, parameter :: grants(*) = [132,131,116,76,60,59,0]
        integer, parameter :: extras(*) = [72,56,56,16,0,0,0]
        integer :: i,status
        real(real64) :: matrix(3),field(2),zero(2),multiplier
        integer(int64) :: bits(5),reference(5)
        call allocate_radial_orbital_set(current_radial_orbitals,2,status)
        if (status /= 0) error stop "fixture orbitals"
        current_radial_orbitals%large_components(2,:) = 1
        integration_last_index = 2
        radial_derivative_over_radius(2) = 1
        call initialize_relativity(1.0_real64)
        zero = 0
        call reset_density_epochs(parallel=.true.)
        call measure_cache(needs)
        if (needs%table /= 60 .or. needs%demand /= 132) error stop "incorrect cache demand"
        do i = 1,size(grants)
            call begin_density_epoch()
            call apply_cache_grant(needs,int(grants(i),int64),"fixture")
            call check_weight(1,1.0_real64,0.125_real64)
            if (on_demand .neqv. (grants(i) < 60)) error stop "replay threshold"
            if (density_peak_bytes /= extras(i)) error stop "optional cache threshold"
            field = direct_coefficients(1)
            multiplier = varied_pair_multiplier(1,2,1.0_real64,1.0_real64,field,zero,zero,zero,zero,zero,1)
            if (multiplier /= 0.0625_real64) error stop "multiplier projection"
            call release_contractions()
            if (allocated(contracted_values) .or. table_bytes /= 0) error stop "cache overlaps matrix"
            matrix = 0
            call angular_input%select_block(1)
            call add_angular_matrix(1,matrix,1,solver_now,profile_channel)
            if (any(matrix /= [0.0_real64,0.25_real64,0.0_real64])) error stop "matrix element"
            bits = transfer([field(2),multiplier,matrix],bits)
            if (i == 1) reference = bits
            if (any(reference /= bits)) error stop "cache path changed output bits"
        end do
    end subroutine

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
