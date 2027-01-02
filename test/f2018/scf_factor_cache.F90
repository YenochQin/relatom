! Compare both exchange sources on a mixed-support, mixed-sign two-orbital fixture.
program scf_factor_cache
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: iso_c_binding, only: c_size_t
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_overflow, ieee_underflow, &
        ieee_invalid, ieee_divide_by_zero
    use radial_grid_factors, only: factor_usage, factor_storage_bytes, copy_factor_column, &
        invalidate_radial_grid, publish_radial_grid, release_radial_grid_factors
    use scf_radial_factors, only: scf_factor_count, prepare_scf_factors, scf_factor_metadata
    use relativistic_parameters, only: initialize_relativity, relativity
    use radial_grid_state, only: radial_grid_scale, radial_point_count, transformed_grid_step, asymptotic_grid_step, &
        radial_derivative_over_radius
    use radial_grid_setup, only: initialize_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunctions, only: w => current_radial_orbitals, allocate_radial_orbital_set
    use orbital_csf_basis, only: orbital_kappa
    use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
    use nuclear_potential_state, only: negative_radius_times_potential
    use atomic_calculation_state, only: nuclear_charge
    use scf_iteration_state, only: direct_coefficient_count, direct_coefficients, direct_orbital_indices, release_scf_workspace
    use scf_radial_potentials, only: large_exchange_source, small_exchange_source
    use apply_off_diagonal_integrals_interface, only: apply_off_diagonal_integrals
#ifdef CHECK_MPI
    use mpi_f08, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_world
    use mpi_radial_grid_factors, only: agree_radial_capacity
#endif
    implicit none (type, external)
#ifdef WRAP_MALLOC
    interface
        subroutine fail_radial_allocation(bytes) bind(c)
            import c_size_t
            implicit none (type, external)
            integer(c_size_t), value :: bytes
        end subroutine
    end interface
#endif
    integer, parameter :: n = 51
    integer :: i, status, rank
    integer(int64) :: full, one, generation, reference(2*n), actual(2*n)
    real(real64) :: values(2:n), expected(2:n)
    logical :: flags(4), hit

    rank = 0
#ifdef CHECK_MPI
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,rank)
#endif
    radial_point_count = n
    radial_grid_scale = 1.0e-4_real64
    transformed_grid_step = 0.05_real64
    asymptotic_grid_step = 0
    call initialize_radial_stencil_weights()
    call initialize_radial_grid()
    call initialize_relativity(137.0_real64)
    nuclear_charge = 28
    nuclear_model_parameter_count = 0
    call calculate_nuclear_coulomb_potential()
    call allocate_radial_orbital_set(w,2,status)
    if (status /= 0) error stop "test orbitals"
    w%last_grid_index = [n-5,n]
    do i = 1,n
        w%large_components(i,:) = [1.0_real64,-0.75_real64]/i
        w%small_components(i,:) = [-0.1_real64,0.08_real64]/i
    end do
    orbital_kappa(:2) = [-1,2]
    allocate(direct_coefficients(2),direct_orbital_indices(2))
    direct_coefficients = [0.7_real64,-0.3_real64]
    direct_orbital_indices = [1,2]
    direct_coefficient_count = 2
    one = factor_storage_bytes(n,1)+scf_factor_metadata
    full = factor_storage_bytes(n,2)+scf_factor_metadata
    call sample(reference)
    call check(0_int64,0)
    call check(one-1,0)
    call check(merge(one,full,rank==0),1)
    call check(full,2)
    generation = factor_usage%publications
    call check(full,2)
    call initialize_relativity(121.0_real64)
    call refresh()
    nuclear_model_parameter_count = 2
    nuclear_model_parameters = [7.894319604036e-5_real64,9.890591370096e-6_real64]
    call calculate_nuclear_coulomb_potential()
    call refresh()
    radial_grid_scale = 0.2_real64*radial_grid_scale
    call initialize_radial_grid()
    if (scf_factor_count() /= 0) error stop "old grid"
    call calculate_nuclear_coulomb_potential()
    call sample(reference)
#ifdef WRAP_MALLOC
    if (rank == 0) call fail_radial_allocation(2_c_size_t*(n-1)*storage_size(values(2))/8)
    call check(full,0)
#endif
    call check(full,2)
    call ieee_set_flag([ieee_overflow,ieee_underflow,ieee_invalid,ieee_divide_by_zero],.false.)
    call initialize_relativity(tiny(1.0_real64))
    call prepare(full)
    if (scf_factor_count() /= 1) error stop "unsafe potential"
    call invalidate_radial_grid()
    radial_derivative_over_radius(n) = 0
    call publish_radial_grid()
    call prepare(full)
    if (scf_factor_count() /= 0) error stop "singular mesh"
    call ieee_get_flag([ieee_overflow,ieee_underflow,ieee_invalid,ieee_divide_by_zero],flags)
    if (any(flags)) error stop "speculative arithmetic"
    call release_scf_workspace(.true.)
    if (factor_usage%resident /= 0) error stop "SCF leak"
#ifdef CHECK_MPI
    call mpi_finalize()
#endif
contains
    subroutine prepare(limit)
        integer(int64), intent(in) :: limit
#ifdef CHECK_MPI
        call prepare_scf_factors(limit,agree_radial_capacity)
#else
        call prepare_scf_factors(limit)
#endif
    end subroutine

    subroutine sample(bits)
        integer(int64), intent(out) :: bits(2*n)

        large_exchange_source = 0.125_real64
        small_exchange_source = -0.5_real64
        call apply_off_diagonal_integrals()
        bits = transfer([large_exchange_source(:n),small_exchange_source(:n)],[0_int64])
    end subroutine

    subroutine check(limit,count)
        integer(int64), intent(in) :: limit
        integer, intent(in) :: count

        call prepare(limit)
        if (scf_factor_count() /= count) error stop "SCF capacity"
        if (count >= 1) then
            call copy_factor_column(1,values,hit)
            expected = 1.0_real64/(transformed_grid_step*radial_derivative_over_radius(2:n))
            if (.not.hit .or. any(transfer(values,[0_int64]) /= transfer(expected,[0_int64]))) error stop "mesh factor"
        end if
        if (count == 2) then
            call copy_factor_column(2,values,hit)
            expected = negative_radius_times_potential(2:n)/relativity%speed_of_light_au
            if (.not.hit .or. any(transfer(values,[0_int64]) /= transfer(expected,[0_int64]))) error stop "scaled potential"
        end if
        call sample(actual)
        if (any(actual /= reference)) error stop "changed exchange source"
    end subroutine

    subroutine refresh()
        integer(int64) :: uncached(2*n)

        if (scf_factor_count() /= 1) error stop "wrong dependency"
        call sample(reference)
        call check(full,2)
        if (factor_usage%publications /= generation) error stop "unnecessary grid rebuild"
        call release_radial_grid_factors()
        call sample(uncached)
        if (any(uncached /= reference)) error stop "stale second column"
        call check(full,2)
        generation = factor_usage%publications
    end subroutine
end program scf_factor_cache
