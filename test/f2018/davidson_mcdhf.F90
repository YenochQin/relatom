! Cross the production boundary, then exercise the Zn block sizes and the 4001-row regression.
! Only the first and last coordinates couple. The other low roots are exact.
program davidson_mcdhf
    use scf_detail, only: select_detail
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
#ifdef CI_MPI
    use solver_dimensions, only: read_options => read_davidson_options
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_world, mpi_comm_size, mpi_comm_rank, mpi_rank, mpi_process_count
    use diagonalize_hamiltonian_block_mpi_interface, only: diagonalize_hamiltonian_block => diagonalize_hamiltonian_block_mpi
#else
    use solver_dimensions, only: read_options => read_davidson_options
    use serial_mpi_context, only: mpi_rank, mpi_process_count
    use diagonalize_hamiltonian_block_interface, only: diagonalize_hamiltonian_block
#endif
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, highest_selected_level_by_block
    use scf_policy, only: configure_scf_policy, policy_defaults, choice_length
    use solver_dimensions, only: davidson_options
    use orbital_csf_basis, only: csf_count
    use atomic_calculation_state, only: requested_level_indices
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices
    implicit none (type, external)

    type(davidson_options) :: options
    integer, parameter :: offset=5, orders(*)=[1999,2000,2001,3066,4001,4131]
    integer :: n, trial
    integer :: column, position, attempt, levels, level, i
    real(real64) :: coupling, expected, residual
    character(16) :: mode
    character(choice_length) :: settings(size(policy_defaults))
    integer :: invalid

#ifdef CI_MPI
    integer :: status
    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
#else
    mpi_rank = 0
    mpi_process_count = 1
#endif
    settings = policy_defaults
    settings(5) = 'fixed'
    call configure_scf_policy(settings,invalid)
    if (invalid/=0) error stop "invalid diagnostic policy"
    call get_command_argument(1,mode)
    call install_config("mcdhf","detailed_scf"//nul//"true"//nul//"davidson_profile"//nul// &
        merge("compact","default",mode=="compact")//nul)
    call select_detail()
    call read_options(options)
    if (mpi_rank==0) write(*,'(a,i0,a,i0)') "direct_limit=",options%direct_diagonalization_limit, &
        " initial_order=",options%initial_submatrix_order
    n = maxval(orders)
    if (mode == 'limit') n = 4001
    csf_count = n
    allocate(csf_counts_by_block(2),eigenvector_counts_by_block(2),highest_selected_level_by_block(2))
    allocate(shifted_eigenvalues(5),csf_mixing_coefficients(offset+3*n+1),requested_level_indices(5))
    allocate(hamiltonian_values(2*n-1),matrix_partner_indices(2*n-1),stored_segment_end_offsets(0:n))
    csf_counts_by_block = [offset,n]
    highest_selected_level_by_block = [1,3]
    shifted_eigenvalues = -77
    csf_mixing_coefficients = -77
    stored_segment_end_offsets = 0
#ifndef CI_MPI
    ! Starting at e1 on this long tridiagonal chain, 200 iterations cannot
    ! reach the far end. The last Ritz approximation must not enter SCF.
    if (mode == "limit") then
        highest_selected_level_by_block = 1
        eigenvector_counts_by_block = 1
        requested_level_indices = 1
        csf_mixing_coefficients(offset+1:offset+n) = 0
        csf_mixing_coefficients(offset+1) = 1
        do column = 1,n
            if (column > 1) then
                matrix_partner_indices(2*column-2) = column-1
                hamiltonian_values(2*column-2) = -1
            end if
            matrix_partner_indices(2*column-1) = column
            hamiltonian_values(2*column-1) = 2
            stored_segment_end_offsets(column) = 2*column-1
        end do
        call diagonalize_hamiltonian_block(.false.,2,offset,1,offset,n+offset,options)
        error stop "Davidson published unconverged roots"
    end if
#endif
    ! For each iterative block try a cold start, a gap, a zero column and a valid warm start.
    do trial = 1,size(orders)
        n = orders(trial)
        csf_count = n
        csf_counts_by_block(2) = n
        do attempt = 1,merge(1,4,n <= options%direct_diagonalization_limit)
            if (attempt == 1) csf_mixing_coefficients = -77
            levels = merge(2,3,attempt < 3)
            eigenvector_counts_by_block = [1,levels]
            requested_level_indices = [1,1,2,3,1]
            if (levels == 2) requested_level_indices(3) = 3
            if (attempt == 3) csf_mixing_coefficients(offset+2*n+1:offset+3*n) = 0
            coupling = 0.125_real64*attempt
            position = 0
            do column = mpi_rank+1,n,mpi_process_count
                if (column == n) then
                    position = position+1
                    matrix_partner_indices(position) = 1
                    hamiltonian_values(position) = coupling
                end if
                position = position+1
                matrix_partner_indices(position) = column
                hamiltonian_values(position) = min(column,5)
                if (mode == "invalid" .and. column == 2) &
                    hamiltonian_values(position) = ieee_value(coupling,ieee_quiet_nan)
                stored_segment_end_offsets(column) = position
            end do
            call diagonalize_hamiltonian_block(attempt==1,2,offset,1,offset,n+offset,options)
            if (mpi_rank /= 0) cycle
            if (.not. all(ieee_is_finite(shifted_eigenvalues)) .or. &
                .not. all(ieee_is_finite(csf_mixing_coefficients))) error stop "nonfinite MCDHF result"
            if (any(csf_mixing_coefficients(:offset) /= -77) .or. csf_mixing_coefficients(offset+3*n+1) /= -77 .or. &
                shifted_eigenvalues(1) /= -77 .or. shifted_eigenvalues(5) /= -77) error stop "block offset"
            expected = 3-sqrt(4+coupling**2)
            if (abs(shifted_eigenvalues(2)-expected) > 1.e-10_real64) then
                print *, "attempt", attempt, "root 1 expected", expected, "got", shifted_eigenvalues(2)
                error stop "incorrect MCDHF energy"
            end if
            associate(v => csf_mixing_coefficients(offset+1:offset+n))
                residual = hypot((1-expected)*v(1)+coupling*v(n),coupling*v(1)+(5-expected)*v(n))
                if (residual > 1.e-9_real64 .or. v(1) < 0) error stop "MCDHF phase or residual"
            end associate
            do level = 2,levels
                i = requested_level_indices(level+1)
                if (abs(shifted_eigenvalues(level+1)-i) > 1.e-10_real64 .or. &
                    abs(csf_mixing_coefficients(offset+(level-1)*n+i)-1) > 1.e-10_real64) then
                    print *, "attempt", attempt, "root", i, "got", shifted_eigenvalues(level+1)
                    error stop "skipped MCDHF root"
                end if
            end do
        end do
    end do
#ifdef CI_MPI
    call mpi_finalize(status)
#endif
    if (mpi_rank == 0) print *, "PASS MCDHF root selection"
end program
