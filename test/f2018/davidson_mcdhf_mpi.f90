! A real 4001-row sparse block straddles the production MCDHF cold-start limit.
! Only the first and last coordinates couple. The other low roots are exact.
program davidson_mcdhf_mpi
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_world, mpi_comm_size, mpi_comm_rank, mpi_rank, mpi_process_count
    use diagonalize_hamiltonian_block_mpi_interface, only: diagonalize_hamiltonian_block_mpi
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, highest_selected_level_by_block
    use orbital_csf_basis, only: csf_count
    use atomic_calculation_state, only: requested_level_indices
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices
    implicit none (type, external)

    integer, parameter :: n=4001, offset=5
    integer :: status, column, position, attempt, levels, level, i
    real(real64) :: coupling, expected, residual
    character(16) :: mode

    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world,mpi_rank,status)
    call mpi_comm_size(mpi_comm_world,mpi_process_count,status)
    call get_command_argument(1,mode)
    csf_count = n
    allocate(csf_counts_by_block(2),eigenvector_counts_by_block(2),highest_selected_level_by_block(2))
    allocate(shifted_eigenvalues(5),csf_mixing_coefficients(offset+3*n+1),requested_level_indices(5))
    allocate(hamiltonian_values(n+1),matrix_partner_indices(n+1),stored_segment_end_offsets(0:n))
    csf_counts_by_block = [offset,n]
    highest_selected_level_by_block = [1,3]
    shifted_eigenvalues = -77
    csf_mixing_coefficients = -77
    stored_segment_end_offsets = 0
    do attempt = 1,4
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
            if (mode == "invalid" .and. column == 2) hamiltonian_values(position) = ieee_value(coupling,ieee_quiet_nan)
            stored_segment_end_offsets(column) = position
        end do
        call diagonalize_hamiltonian_block_mpi(attempt==1,.false.,2,offset,1,offset,n+offset)
        if (mpi_rank /= 0) cycle
        if (any(csf_mixing_coefficients(:offset) /= -77) .or. csf_mixing_coefficients(offset+3*n+1) /= -77 .or. &
            shifted_eigenvalues(1) /= -77 .or. shifted_eigenvalues(5) /= -77) error stop "block offset"
        expected = 3-sqrt(4+coupling**2)
        if (abs(shifted_eigenvalues(2)-expected) > 1.e-10_real64) error stop "stale warm-start product"
        associate(v => csf_mixing_coefficients(offset+1:offset+n))
            residual = hypot((1-expected)*v(1)+coupling*v(n),coupling*v(1)+(5-expected)*v(n))
            if (residual > 1.e-9_real64 .or. v(1) < 0) error stop "MCDHF phase or residual"
        end associate
        do level = 2,levels
            i = requested_level_indices(level+1)
            if (abs(shifted_eigenvalues(level+1)-i) > 1.e-10_real64 .or. &
                abs(csf_mixing_coefficients(offset+(level-1)*n+i)-1) > 1.e-10_real64) error stop "skipped MCDHF root"
        end do
    end do
    call mpi_finalize(status)
    if (mpi_rank == 0) print *, "PASS MCDHF root selection"
end program
