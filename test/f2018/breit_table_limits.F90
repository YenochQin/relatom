! Production Breit tables on synthetic spinors. Large bases use pair counts and sparse requests only.
program breit_table_limits
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_set_flag, ieee_divide_by_zero
    use relativistic_parameters, only: initialize_relativity
    use atomic_calculation_state, only: nuclear_mass_in_electron_masses, working_tolerance
    use orbital_csf_basis, only: orbital_count, orbital_l, orbital_two_j, orbital_energy_parameters
    use radial_grid_state, only: radial_point_count, radial_grid, radial_grid_derivative, &
        radial_derivative_over_radius, transformed_grid_step
    use radial_grid_factors, only: invalidate_radial_grid, publish_radial_grid
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunctions, only: orbitals => current_radial_orbitals, allocate_radial_orbital_set
    use hamiltonian_correction_flags, only: include_transverse_interaction, include_vacuum_polarization
    use breit_frequency_scale, only: transverse_photon_frequency_scale
    use breit_integral_tables, only: breit_integral_indices_1, breit_integral_indices_2, breit_integral_counts, &
        release_breit_tables, breit_key, reset_breit_workspace
    use breit_integral_tables, only: breit_integral_values_1, breit_integral_values_2
    use breit_table_layout, only: check_ci_integral_basis, breit_table_size
    use breit_rank_offsets, only: first_breit_integral_group_offsets, second_breit_integral_group_offsets
    use prepare_correction_integral_tables_interface, only: reset_ci_tables, prepare_ci_contraction, &
        release_ci_tables
    use lookup_breit_radial_integral_interface, only: lookup_breit_radial_integral
    use breit_radial_integral_1_interface, only: breit_radial_integral_1
    use breit_radial_integral_2_interface, only: breit_radial_integral_2
    use breit_radial_integral_3_interface, only: breit_radial_integral_3
    use breit_radial_integral_4_interface, only: breit_radial_integral_4
    use breit_radial_integral_5_interface, only: breit_radial_integral_5
    use breit_radial_integral_6_interface, only: breit_radial_integral_6
    use rci_restart_records, only: open_rci_restart_file
#ifdef CI_MPI
    use mpi_state, only: mpi_init, mpi_comm_rank, mpi_comm_size, mpi_comm_world, mpi_rank, mpi_process_count, mpi_finalize
    use mpi_io_errors, only: abort_input_mpi
    use tabulate_breit_integrals_1_mpi_interface, only: tabulate_breit_integrals_1_mpi
    use tabulate_breit_integrals_2_mpi_interface, only: tabulate_breit_integrals_2_mpi
#else
    use tabulate_breit_integrals_1_interface, only: tabulate_breit_integrals_1
    use tabulate_breit_integrals_2_interface, only: tabulate_breit_integrals_2
#endif
    implicit none (type, external)

    integer :: i, j, n, status, group, unit
    integer, parameter :: maxima(3) = [11,19,21], old_limits(3) = [114,100,90]
    real(real64) :: x, initial, changed, fresh
    logical :: divided
    character(32) :: mode, path
#ifndef CI_MPI
    integer, parameter :: mpi_rank = 0
    integer :: entries
#endif

#ifdef CI_MPI
    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
#endif
    include_transverse_interaction = .true.
    include_vacuum_polarization = .false.
    nuclear_mass_in_electron_masses = 0.0_real64
    orbital_count = 127
    orbital_two_j = 21
    orbital_l = 10
    call get_command_argument(1,mode)
    if (len_trim(mode) > 0) then
        write(path,'(a,i0)') "matrix.",mpi_rank
#ifdef CI_MPI
        call open_rci_restart_file(unit,path,mode == "restart",mpi=.true.)
#else
        call open_rci_restart_file(unit,path,mode == "restart",mpi=.false.)
#endif
        if (mode == "too_many") orbital_count = 128
        if (mode == "high_l") orbital_l(1) = 11
        if (mode == "high_j") orbital_two_j(1) = 23
        call preflight()
        error stop "unexpectedly accepted oversized table"
    end if
    if (breit_table_size(1,orbital_l,orbital_two_j) /= 11_int64*127**4) error stop "wide first count"
    if (breit_table_size(2,orbital_l,orbital_two_j) /= 10_int64*127**4) error stop "wide second count"
    include_transverse_interaction = .false.
    call preflight()
    include_transverse_interaction = .true.

    ! A few high-l orbitals need not cause an overflow in the full table.
    orbital_l = 0
    orbital_two_j = 1
    do i = 1,3
        orbital_two_j(:3) = maxima(i)
        orbital_l(:3) = (maxima(i)-1)/2
        do n = old_limits(i)-1,old_limits(i)+1
            orbital_count = n
            call preflight()
        end do
    end do
    do n = 126,127
        orbital_count = n
        call preflight()
    end do
    if (breit_key(127,127,127,127,127,9) /= 2684354559_int64) error stop "signed overflow"
    if (breit_key(127,1,1,2,2,17)-breit_key(127,1,1,2,2,1) /= 4294967296_int64) error stop "rank alias"

    call initialize_relativity(137.0_real64)
    working_tolerance = 1.0e-12_real64
    transverse_photon_frequency_scale = 1.0_real64
    orbital_energy_parameters = 0.0_real64
    call invalidate_radial_grid()
    radial_point_count = 51
    transformed_grid_step = 0.1_real64
    call initialize_radial_stencil_weights()
    call allocate_radial_orbital_set(orbitals,127,status)
    if (status /= 0) error stop "orbital allocation"
    orbitals%last_grid_index = radial_point_count
    radial_grid_derivative = 1.0_real64
    radial_derivative_over_radius = 0.0_real64
    do i = 1,radial_point_count
        x = real(i-1,real64)*transformed_grid_step
        radial_grid(i) = x
        if (i > 1) radial_derivative_over_radius(i) = 1.0_real64/x
        orbitals%large_components(i,:) = x*x/(1.0_real64+x*x)
        orbitals%small_components(i,:) = x/(1.0_real64+x*x)
    end do
    call publish_radial_grid()
    orbitals%large_components(:,2) = 2.0_real64*orbitals%large_components(:,2)
    call ieee_set_flag(ieee_divide_by_zero,.false.)
    do group = 3,6
        call check_cached(group,17)
        call check_cached(group,1)
        call check_cached(group,9)
        call check_cached(group,17)
        call check_cached(group,1)
        if (breit_integral_counts(group) /= 3) error stop "cache insertion or lookup"
    end do
    call check_slot_lifetime()
    if (any(breit_integral_counts(3:6) /= 3)) error stop "workspace invalidated ordered entries"
    ! The second, reversed pair of labels has a distinct cache key even at the same order.
    call breit_radial_integral_3(2,3,1,1,1,changed)
    call close_to(changed,lookup_breit_radial_integral(3,2,3,1,1,1))
    call breit_radial_integral_4(2,2,1,1,1,changed)
    call close_to(changed,lookup_breit_radial_integral(4,2,2,1,1,1))
    call breit_radial_integral_5(2,1,1,2,1,changed)
    call close_to(changed,lookup_breit_radial_integral(5,2,1,1,2,1))
    call breit_radial_integral_6(2,1,2,1,2,changed)
    call close_to(changed,lookup_breit_radial_integral(6,2,1,2,1,2))
    if (any(breit_integral_counts(3:6) /= 4)) error stop "ordered pair labels"
    call ieee_get_flag(ieee_divide_by_zero,divided)
    if (divided) error stop "Hartree grid padding division"

    call breit_radial_integral_4(1,1,1,1,1,initial)
    orbitals%large_components(:,1) = orbitals%large_components(:,2)
    orbitals%large_components(:,2) = 0.5_real64*orbitals%large_components(:,1)
    call reset_ci_tables()
    call breit_radial_integral_4(1,1,1,1,1,changed)
    call close_to(changed,4.0_real64*initial)

    ! Fill past the original allocation in sorted order and revisit both sides of the growth point.
    call reset_ci_tables()
    do i = 4,104
        do j = 4,104
            call breit_radial_integral_4(i,i,j,j,1,changed)
        end do
    end do
    if (breit_integral_counts(4) /= 10201) error stop "growth count"
    do i = 4,104,100
        call breit_radial_integral_4(i,i,i,i,1,changed)
        call close_to(changed,lookup_breit_radial_integral(4,i,i,i,i,1))
    end do
    if (breit_integral_counts(4) /= 10201) error stop "growth lookup"

    orbital_count = 3
    orbital_energy_parameters(2) = 10.0_real64
    call preflight()
    call breit_radial_integral_5(1,2,1,2,9,initial)
    orbital_energy_parameters(2) = 20.0_real64
    call reset_ci_tables()
    call breit_radial_integral_5(1,2,1,2,9,changed)
    call release_breit_tables()
    fresh = lookup_breit_radial_integral(5,1,2,1,2,9)
    call close_to(changed,fresh)
    if (abs(initial-fresh) <= epsilon(fresh)*abs(fresh)) error stop "ineffective frequency probe"

    do i = 1,2
        orbital_count = i+1
        if (i == 2) then
            orbital_l(3) = 9
            orbital_two_j(3) = 19
        end if
        call preflight()
#ifdef CI_MPI
        call tabulate_breit_integrals_1_mpi(mpi_rank,mpi_process_count,j)
        call tabulate_breit_integrals_2_mpi(mpi_rank,mpi_process_count,j)
#else
        call tabulate_breit_integrals_1(0,1,entries,j)
        call tabulate_breit_integrals_2(0,1,entries,j)
#endif
        call check_partial_tables()
        call prepare_ci_contraction()
        call verify_slices(1,breit_integral_indices_1,first_breit_integral_group_offsets)
        call verify_slices(2,breit_integral_indices_2,second_breit_integral_group_offsets)
    end do
    call release_ci_tables()
    call release_ci_tables()
    if (allocated(breit_integral_indices_1) .or. allocated(breit_integral_indices_2)) error stop "table cleanup"
#ifdef CI_MPI
    call mpi_finalize(status)
#endif
contains
    ! Simulate either installed group at the phase boundary, without synthesizing a persistent cache identity.
    subroutine check_partial_tables()
        use breit_radial_powers, only: prepare_breit_powers
        use breit_kernel_cache, only: prepare_kernel_cache
        use radial_grid_factors, only: factor_usage
#ifdef CI_MPI
        use mpi_radial_grid_factors, only: agree_radial_capacity
#endif
        integer, allocatable :: keys1(:), keys2(:)
        integer(int64), allocatable :: values1(:), values2(:)

        keys1 = breit_integral_indices_1
        keys2 = breit_integral_indices_2
        values1 = transfer(breit_integral_values_1,[0_int64])
        values2 = transfer(breit_integral_values_2,[0_int64])
        deallocate(breit_integral_indices_1,breit_integral_values_1)
#ifdef CI_MPI
        call prepare_breit_powers(.true.,[.false.,.true.],131072_int64,agree_radial_capacity)
        call prepare_kernel_cache(.true.,[.false.,.true.],orbital_count,262144_int64,agree_radial_capacity)
#else
        call prepare_breit_powers(.true.,[.false.,.true.],131072_int64)
        call prepare_kernel_cache(.true.,[.false.,.true.],orbital_count,262144_int64)
#endif
        if (factor_usage%columns == 0 .and. size(keys1) > 0) error stop "missing power cache"
#ifdef CI_MPI
        call tabulate_breit_integrals_1_mpi(mpi_rank,mpi_process_count,j)
#else
        call tabulate_breit_integrals_1(0,1,entries,j)
#endif
        if (any(keys2 /= breit_integral_indices_2)) error stop "lost installed group 2"
        if (any(values2 /= transfer(breit_integral_values_2,[0_int64]))) error stop "changed installed group 2"
        deallocate(breit_integral_indices_2,breit_integral_values_2)
#ifdef CI_MPI
        call prepare_breit_powers(.true.,[.true.,.false.],131072_int64,agree_radial_capacity)
        call prepare_kernel_cache(.true.,[.true.,.false.],orbital_count,262144_int64,agree_radial_capacity)
#else
        call prepare_breit_powers(.true.,[.true.,.false.],131072_int64)
        call prepare_kernel_cache(.true.,[.true.,.false.],orbital_count,262144_int64)
#endif
        if (factor_usage%columns == 0 .and. size(keys2) > 0) error stop "missing power cache"
#ifdef CI_MPI
        call tabulate_breit_integrals_2_mpi(mpi_rank,mpi_process_count,j)
#else
        call tabulate_breit_integrals_2(0,1,entries,j)
#endif
        if (any(keys1 /= breit_integral_indices_1) .or. any(keys2 /= breit_integral_indices_2)) error stop "rebuilt keys"
        if (any(values1 /= transfer(breit_integral_values_1,[0_int64]))) error stop "rebuilt group 1"
        if (any(values2 /= transfer(breit_integral_values_2,[0_int64]))) error stop "rebuilt group 2"
    end subroutine

    subroutine check_slot_lifetime()
        use breit_bessel_workspace, only: breit_photon_wave_numbers, breit_phi_minus_one
        use breit_bessel_cache_keys, only: breit_bessel_kernel_keys
        integer :: change
        real(real64) :: value, reference, saved_grid(51), frequency(2), phi(2,2,51)

        saved_grid = radial_grid(:51)
        orbital_energy_parameters(2:3) = [1.0_real64,2.0_real64]
        call reset_breit_workspace()
        value = lookup_breit_radial_integral(2,1,2,1,3,2)
        do change = 1,6
            select case (change)
            case (1)
                orbital_energy_parameters(2) = 3.0_real64
            case (2)
                call initialize_relativity(122.0_real64)
            case (3)
                call invalidate_radial_grid()
                radial_grid(:51) = 2*saved_grid
                call publish_radial_grid()
            case (4)
                transverse_photon_frequency_scale = 0.0_real64
            case (5)
                transverse_photon_frequency_scale = 1.0_real64
            case (6)
                working_tolerance = 0.5_real64
            end select
            ! Type 2 has a four-key shortcut before the ordinary single-slot check.
            value = lookup_breit_radial_integral(2,1,2,1,3,2)
            frequency = breit_photon_wave_numbers
            phi = breit_phi_minus_one(:,:,:51)
            call reset_breit_workspace()
            if (any(breit_bessel_kernel_keys /= 0) .or. any(breit_photon_wave_numbers /= 0)) error stop "slot reset"
            reference = lookup_breit_radial_integral(2,1,2,1,3,2)
            if (transfer(value,0_int64) /= transfer(reference,0_int64)) error stop "stale type 2"
            if (any(transfer(frequency,[0_int64]) /= transfer(breit_photon_wave_numbers,[0_int64]))) error stop "frequency"
            if (any(transfer(phi,[0_int64]) /= transfer(breit_phi_minus_one(:,:,:51),[0_int64]))) error stop "stale kernel"
        end do
        call invalidate_radial_grid()
        radial_grid(:51) = saved_grid
        call publish_radial_grid()
        orbital_energy_parameters(2:3) = 0.0_real64
        working_tolerance = 1.0e-12_real64
        call initialize_relativity(137.0_real64)
        call reset_breit_workspace()
    end subroutine

    subroutine preflight()
#ifdef CI_MPI
        call check_ci_integral_basis(abort_input_mpi)
#else
        call check_ci_integral_basis()
#endif
        call reset_ci_tables()
    end subroutine preflight

    subroutine check_cached(kind_index,order)
        integer, intent(in) :: kind_index,order
        real(real64) :: value, reference

        select case (kind_index)
        case (3)
            call breit_radial_integral_3(1,1,2,3,order,value)
            reference = lookup_breit_radial_integral(3,1,1,2,3,order)
        case (4)
            call breit_radial_integral_4(1,1,2,2,order,value)
            reference = lookup_breit_radial_integral(4,1,1,2,2,order)
        case (5)
            call breit_radial_integral_5(1,2,2,1,order,value)
            reference = lookup_breit_radial_integral(5,1,2,2,1,order)
        case (6)
            call breit_radial_integral_6(1,2,1,2,order+1,value)
            reference = lookup_breit_radial_integral(6,1,2,1,2,order+1)
        end select
        call close_to(value,reference)
    end subroutine check_cached

    subroutine verify_slices(kind_index,labels,offsets)
        integer, intent(in) :: kind_index,labels(:),offsets(0:)
        integer :: order,pos,a,b,c,d,key,base
        real(real64) :: value

        base = orbital_count+1
        if (offsets(0) /= 1 .or. offsets(ubound(offsets,1)) /= size(labels)+1) error stop "slice endpoints"
        do order = 0,ubound(offsets,1)-1
            do pos = offsets(order),offsets(order+1)-1
                if (pos > offsets(order)) then
                    if (labels(pos) <= labels(pos-1)) error stop "unsorted labels"
                end if
                key = labels(pos)
                a = key/base**3
                b = mod(key/base**2,base)
                c = mod(key/base,base)
                d = mod(key,base)
                if (kind_index == 1) then
                    call breit_radial_integral_1(a,b,c,d,order,value)
                else
                    call breit_radial_integral_2(a,b,c,d,order,value)
                end if
                call close_to(value,lookup_breit_radial_integral(kind_index,a,b,c,d,order))
            end do
        end do
    end subroutine verify_slices

    subroutine close_to(value,reference)
        real(real64), intent(in) :: value,reference
        if (.not. all(ieee_is_finite([value,reference]))) error stop "nonfinite integral"
        if (abs(value-reference) > 1.0e-11_real64*max(abs(reference),tiny(reference))) error stop "wrong integral"
    end subroutine close_to
end program breit_table_limits
