! Exercise the two shared frequencies and both order positions against cold four-slot evaluations.
program breit_kernel_cache_test
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: iso_c_binding, only: c_size_t
    use radial_grid_factors, only: invalidate_radial_grid, publish_radial_grid
    use radial_grid_state, only: radial_grid, radial_point_count, radial_grid_derivative, radial_derivative_over_radius, &
        transformed_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunctions, only: w => current_radial_orbitals, allocate_radial_orbital_set
    use atomic_calculation_state, only: working_tolerance
    use relativistic_parameters, only: initialize_relativity
    use orbital_csf_basis, only: orbital_count, orbital_energy_parameters
    use breit_rank_offsets, only: valid_breit_order, maximum_breit_multipole_rank
    use breit_frequency_scale, only: transverse_photon_frequency_scale
    use breit_kernel_cache, only: prepare_kernel_cache, kernel_usage, kernel_storage_bytes
    use breit_bessel_workspace, only: wave => breit_photon_wave_numbers, phi => breit_phi_minus_one, &
        psi => breit_psi_minus_one
    use breit_bessel_cache_keys, only: breit_bessel_kernel_keys, clear_kernel_keys
    use breit_integral_tables, only: reset_breit_workspace, release_breit_tables
    use lookup_breit_radial_integral_interface, only: lookup => lookup_breit_radial_integral
    use build_breit_bessel_kernels_interface, only: build => build_breit_bessel_kernels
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
    integer, parameter :: n = 51, top = maximum_breit_multipole_rank, capacities(*) = [0,1,3,4,20]
    logical, parameter :: cold(2) = [.false.,.false.]
    integer :: i, rank, status, j, k
    real(real64) :: x, thresholds(2), value, expected, p(2,2,n), q(2,2,n), frequencies(2)
    integer(int64) :: limit
    character(16) :: mode

#ifdef CHECK_MPI
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,rank)
#else
    rank = 0
#endif
    call get_command_argument(1,mode)
    if (mode == "negative") call build(1,2,1,1,-1)
    if (mode == "high") call build(1,2,1,1,top+2)
    if (mode == "type6") value = lookup(6,1,2,1,2,top+1)
    if (mode == "type2") value = lookup(2,1,2,1,2,0)
    if (len_trim(mode) > 0) stop
    if (.not.valid_breit_order(3,0) .or. .not.valid_breit_order(1,top+1)) error stop "legal boundary"
    if (valid_breit_order(6,0) .or. valid_breit_order(2,top+1)) error stop "derived order"
    call initialize_relativity(1.0_real64)
    working_tolerance = 1.e-12_real64
    transverse_photon_frequency_scale = 1
    orbital_count = 4
    orbital_energy_parameters(:4) = [0.0_real64,0.25_real64,0.0_real64,0.75_real64]
    call invalidate_radial_grid()
    radial_point_count = n
    transformed_grid_step = 0.1_real64
    call initialize_radial_stencil_weights()
    call allocate_radial_orbital_set(w,4,status)
    if (status /= 0) error stop "spinors"
    w%last_grid_index = [n,n-4,n-1,n]
    do i = 1,n
        x = real(i-1,real64)*transformed_grid_step
        radial_grid(i) = x
        radial_grid_derivative(i) = 1
        if (i > 1) radial_derivative_over_radius(i) = 1/x
        w%large_components(i,:) = x*x/(1+x*x)
        w%small_components(i,:) = x/(1+x*x)
    end do
    call publish_radial_grid()
    limit = kernel_storage_bytes(n,4)+8
    call prepare(.false.,cold,limit,0)
    call prepare(.true.,.not.cold,limit,0)
    call prepare(.true.,cold,kernel_storage_bytes(n,1)+7,0)
    call prepare(.true.,cold,merge(limit,kernel_storage_bytes(n,20)+8,rank==0),4)
#ifdef WRAP_MALLOC
    if (rank == 0) call fail_radial_allocation(2_c_size_t*n*4*8)
    call prepare(.true.,cold,limit,0)
    if (kernel_usage%failures /= 1) error stop "allocation did not roll back"
#endif
    call reset_breit_workspace()
    expected = lookup(2,1,2,3,4,2)
    frequencies = wave
    p = phi(:,:,:n)
    q = psi(:,:,:n)
    do i = 1,size(capacities)
        call prepare(.true.,cold,kernel_storage_bytes(n,capacities(i))+8,capacities(i))
        call reset_breit_workspace(2)
        do j = 1,2
            value = lookup(2,1,2,3,4,2)
            call check_pair(value)
            value = lookup(2,3,4,1,2,2)
            call check_pair(value)
            ! Displace every original slot. With room for both pairs the next
            ! pass must be able to restore both orders and both frequencies.
            value = lookup(2,1,1,1,1,2)
            value = lookup(2,2,3,2,3,2)
            call clear_kernel_keys()
            wave = -1
            phi(:,:,:n) = -1
            psi(:,:,:n) = -1
        end do
    end do
    call reset_breit_workspace(1)
    thresholds = [sqrt(0.1_real64*working_tolerance)**2,1.e-10_real64]
    do i = 1,2
        do j = -1,1
            x = thresholds(i)
            if (j /= 0) x = nearest(x,real(j,real64))
            orbital_energy_parameters(2) = x
            call clear_kernel_keys()
            value = lookup(2,1,2,3,4,1)
            call clear_kernel_keys()
            call check_bits(lookup(2,1,2,3,4,1),value)
            call check_bits(wave(1),x)
            if (x < thresholds(1) .neqv. all(phi(1,1,:n) == 0)) error stop "Bessel threshold"
            call reset_breit_workspace(2)
            call check_bits(lookup(2,1,2,3,4,1),value)
        end do
    end do
    orbital_energy_parameters(2) = 0.25_real64
    do k = 0,top+1
        call build(1,2,1,1,k)
        call build(2,1,1,2,k)
        call check_bits(wave(2),0.25_real64)
        if (any(transfer(phi(1,1,:n),[0_int64]) /= transfer(phi(1,2,:n),[0_int64]))) error stop "copy phi"
        if (any(transfer(psi(1,1,:n),[0_int64]) /= transfer(psi(1,2,:n),[0_int64]))) error stop "copy psi"
        call build(3,4,2,1,1)
        call build(1,2,1,1,k)
        call check_bits(wave(1),0.25_real64)
    end do
    call release_breit_tables()
    call release_breit_tables()
    if (kernel_usage%resident /= 0 .or. any(breit_bessel_kernel_keys /= 0)) error stop "release"
    write(*,'(*(g0))') "rank=",rank," fixed=",kernel_storage_bytes(n,1)-2*n*8-72," peak=",kernel_usage%peak
#ifdef CHECK_MPI
    call mpi_finalize()
#endif
contains
    subroutine prepare(enabled,installed,budget,count)
        logical, intent(in) :: enabled,installed(2)
        integer(int64), intent(in) :: budget
        integer, intent(in) :: count
#ifdef CHECK_MPI
        call prepare_kernel_cache(enabled,installed,orbital_count,budget,agree_radial_capacity)
#else
        call prepare_kernel_cache(enabled,installed,orbital_count,budget)
#endif
        if (kernel_usage%capacity /= count) error stop "capacity"
        if (kernel_usage%resident /= kernel_storage_bytes(n,count)) error stop "account"
    end subroutine

    subroutine check_pair(actual)
        real(real64), intent(in) :: actual

        call check_bits(actual,expected)
        if (any(transfer(wave,[0_int64]) /= transfer(frequencies,[0_int64]))) error stop "frequencies"
        if (any(transfer(phi(:,:,:n),[0_int64]) /= transfer(p,[0_int64]))) error stop "phi"
        if (any(transfer(psi(:,:,:n),[0_int64]) /= transfer(q,[0_int64]))) error stop "psi"
    end subroutine

    subroutine check_bits(actual,reference)
        real(real64), intent(in) :: actual,reference
        if (transfer(actual,0_int64) /= transfer(reference,0_int64)) error stop "changed value"
    end subroutine
end program breit_kernel_cache_test
