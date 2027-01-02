! Disposable raw columns exercise storage without adding a production kernel.
module radial_fixture
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use radial_grid_factors
    use radial_grid_state, only: radial_grid, radial_grid_derivative, radial_derivative_over_radius, &
        radial_point_count, transformed_grid_step
#ifdef CHECK_MPI
    use mpi_radial_grid_factors, only: agree_radial_capacity
#endif
    implicit none (type, external)
    integer :: rank = 0, last_rank = 0
    logical :: refuse = .false.
contains
    subroutine copy_inputs(r,dr,ratio,step,values,ok)
        real(real64), intent(in) :: r(2:),dr(2:),ratio(2:),step
        real(real64), intent(out) :: values(2:,:)
        logical, intent(out) :: ok

        ok = .not.refuse
        if (.not.ok) return
        if (size(r) /= radial_point_count-1 .or. size(values,1) /= size(r)) error stop "physical extent"
        if (transfer(step,0_int64) /= transfer(transformed_grid_step,0_int64)) error stop "grid step"
        values(:,1) = r
        if (size(values,2) >= 2) values(:,2) = dr
        if (size(values,2) >= 3) values(:,3) = ratio
    end subroutine

    subroutine prepare(limit,expected,scaled)
        integer(int64), intent(in) :: limit
        integer, intent(in) :: expected
        logical, intent(in) :: scaled

        call prepare_radial_grid_factors(3,limit,0_int64,copy_inputs, &
#ifdef CHECK_MPI
            agree=agree_radial_capacity, &
#endif
            needs_light=scaled,needs_potential=scaled)
        if (factor_usage%columns /= expected .or. factor_usage%pending /= 0) error stop "capacity"
        if (factor_usage%resident /= factor_storage_bytes(radial_point_count,expected)) error stop "ownership"
        if (grid_factors_current() .neqv. (expected > 0)) error stop "publication"
    end subroutine
end module radial_fixture

program radial_factor_lifecycle
    use radial_fixture
#ifdef CHECK_OWNERS
    use scf_iteration_state, only: release_scf_workspace
    use prepare_correction_integral_tables_interface, only: reset_ci_tables, prepare_ci_contraction, release_ci_tables
    use hamiltonian_correction_flags, only: include_vacuum_polarization
#endif
    use, intrinsic :: iso_c_binding, only: c_size_t
    use grasp_parameters, only: max_radial_points
    use relativistic_parameters, only: initialize_relativity
    use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
    use atomic_calculation_state, only: nuclear_charge
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count
#ifdef CHECK_MPI
    use mpi_f08, only: mpi_init, mpi_finalize, mpi_comm_world, mpi_comm_rank, mpi_comm_size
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
    integer, parameter :: n = max_radial_points
    integer(int64) :: one, full, epoch
    real(real64) :: result(2:n)
    logical :: hit
    integer :: i

#ifdef CHECK_MPI
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,rank)
    call mpi_comm_size(mpi_comm_world,last_rank)
    last_rank = last_rank-1
    if (last_rank /= 1) error stop "two ranks required"
#endif
    call invalidate_radial_grid()
    radial_point_count = n
    transformed_grid_step = 0.125_real64
    radial_grid = -1
    radial_grid(1:n) = [(real(i-1,real64),i=1,n)]
    radial_grid_derivative(1:n) = 2
    radial_derivative_over_radius(2:n) = 2.0_real64/radial_grid(2:n)
    call publish_radial_grid()
    call initialize_relativity(137.0_real64)
    nuclear_charge = 28
    nuclear_model_parameter_count = 0
    call calculate_nuclear_coulomb_potential()
    one = factor_storage_bytes(n,1)
    full = factor_storage_bytes(n,3)
    if (radial_capacity(n,3,huge(full),huge(full)) /= 0) error stop "overflow"
    if (radial_capacity(n,3,full,full-one) /= 1) error stop "coexisting bytes"
    if (radial_capacity(n,0,full,0_int64) /= 0) error stop "empty demand"
    call prepare(0_int64,0,.false.)
    call prepare(one-1,0,.false.)
    call prepare(merge(0_int64,full,rank==last_rank),0,.false.)
    if (factor_usage%attempts /= 0) error stop "allocation without room"
    call prepare(merge(one,full,rank==last_rank),1,.false.)
    result = -7
    call copy_factor_column(2,result,hit)
    if (hit .or. any(result /= -7)) error stop "partial capacity fallback"
    call copy_factor_column(1,result,hit)
    if (.not.hit .or. any(result /= radial_grid(2:n))) error stop "physical column"
    call prepare(full,3,.false.)
    call copy_factor_column(3,result,hit)
    if (.not.hit .or. any(result /= radial_derivative_over_radius(2:n))) error stop "full capacity"
    if (factor_usage%peak /= full .or. any(radial_grid(n+1:) /= -1)) error stop "peak or padding"
    call initialize_relativity(138.0_real64)
    call calculate_nuclear_coulomb_potential()
    if (.not.grid_factors_current()) error stop "independent grid column lost"
    call prepare(full,3,.true.)
    call initialize_relativity(139.0_real64)
    if (grid_factors_current()) error stop "stale light speed"
    call prepare(full,3,.true.)
    call calculate_nuclear_coulomb_potential()
    if (grid_factors_current() .or. factor_usage%resident /= 0) error stop "stale potential"
    call prepare(full,3,.false.)
    epoch = grid_generation
    call invalidate_radial_grid()
    if (grid_ready .or. potential_ready .or. grid_factors_current()) error stop "stale grid"
    radial_grid(2:n) = radial_grid(2:n)*2
    radial_derivative_over_radius(2:n) = 2.0_real64/radial_grid(2:n)
    call publish_radial_grid()
    call prepare(full,3,.false.)
    call copy_factor_column(1,result,hit)
    if (.not.hit .or. grid_generation == epoch .or. any(result /= radial_grid(2:n))) error stop "same length grid"
    refuse = rank == last_rank
    call prepare(full,0,.false.)
    if (factor_usage%failures /= 1) error stop "builder rollback"
    refuse = .false.
#ifdef WRAP_MALLOC
    if (rank == last_rank) call fail_radial_allocation(3_c_size_t*(n-1)*storage_size(result(2))/8)
    call prepare(full,0,.false.)
    if (factor_usage%failures /= 2) error stop "allocation rollback"
#endif
    call prepare(full,3,.false.)
#ifdef CHECK_OWNERS
    call release_scf_workspace(.true.)
    if (factor_usage%resident /= 0) error stop "SCF lifetime"
    call prepare(full,3,.false.)
    call reset_ci_tables()
    if (factor_usage%resident /= 0) error stop "CI reset"
    call prepare(full,3,.false.)
    include_vacuum_polarization = .false.
    call prepare_ci_contraction()
    if (factor_usage%resident /= 0) error stop "CI handoff"
    call prepare(full,3,.false.)
    call release_ci_tables()
    if (factor_usage%resident /= 0) error stop "CI release"
#endif
    call release_radial_grid_factors()
    call release_radial_grid_factors()
    if (factor_usage%resident /= 0 .or. factor_usage%publications /= factor_usage%releases) error stop "release"
    write(*,'(*(g0))') "rank=",rank," fixed=",factor_overhead," one=",one," peak=",factor_usage%peak, &
        " attempts=",factor_usage%attempts," failures=",factor_usage%failures," releases=",factor_usage%releases
#ifdef CHECK_MPI
    call mpi_finalize()
#endif
end program radial_factor_lifecycle
