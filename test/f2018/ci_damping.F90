program ci_damping
    use solver_dimensions, only: davidson_options
    use mixing_file_format, only: open_mixing_stream
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use ci_fixture, only: shifted_eigenvalues, csf_mixing_coefficients, solves, fixture_mode
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use ci_root_phase, only: orient_ci_root
    use scf_damping_factors, only: mixing_damping_factors
    use atomic_calculation_state, only: electron_count, requested_level_indices, selected_level_count, highest_requested_level_index
    use debug_output_settings, only: general_debug_flags
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block, eigenvector_counts_by_block, &
        highest_selected_level_by_block
    use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets
    use mcp_file_metadata, only: max_mcp_file_multipole_rank, mcp_input_units
    use calculation_file_units, only: mixing_output_unit
    use orbital_csf_basis, only: csf_count, orbital_count
    use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
        eigenvalue_offsets_by_block, mixing_offsets_by_block
    use block_mean_energies, only: mean_energy_by_block
    use level_symmetry_metadata, only: packed_block_symmetries
#ifdef CI_MPI
    use mpi_io_errors, only: abort_input_mpi
    use mpi_state, only: processor_name, mpi_error_code, processor_name_length, mpi_rank, &
        mpi_process_count, mpi_finalize, initialize_mpi_runtime
    use solve_hamiltonian_blocks_mpi_interface, only: solve_hamiltonian_blocks_mpi
#else
    use serial_mpi_context, only: mpi_rank, mpi_process_count
    use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
#endif
#ifdef CI_INDEXED
    use mpi_mcp_calculation_input, only: indexed_input
#endif
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    integer :: channel_suffix, i, records, local_size, output_status
    real(real64) :: probe(2)
    real(real64), parameter :: tol = 1e-12_real64
    call get_command_argument(1, fixture_mode)
#ifdef CI_MPI
    call initialize_mpi_runtime(mpi_rank,mpi_process_count,processor_name,processor_name_length)
#else
    mpi_rank = 0
    mpi_process_count = 1
#endif
    select case (fixture_mode)
    case ("raw-zero")
        probe = 0.0_real64
#ifdef CI_MPI
        call orient_ci_root(probe, 3, 7, "diagonalization", normalize=.false., abort_handler=abort_input_mpi)
#else
        call orient_ci_root(probe, 3, 7, "diagonalization", normalize=.false.)
#endif
        error stop "zero raw root was accepted"
    case ("")
        ! A tie uses the first component for phase, even at extreme amplitudes.
        probe = [-tiny(1.0_real64), tiny(1.0_real64)]
        call orient_ci_root(probe, 1, 1, "damping", normalize=.true.)
        if (maxval(abs(probe - [1.0_real64,-1.0_real64]/sqrt(2.0_real64))) > tol .or. &
            .not. all(ieee_is_finite(probe))) error stop "tiny nonzero root"
        probe = [-huge(1.0_real64), huge(1.0_real64)]
        call orient_ci_root(probe, 1, 1, "damping", normalize=.true.)
        if (maxval(abs(probe - [1.0_real64,-1.0_real64]/sqrt(2.0_real64))) > tol .or. &
            .not. all(ieee_is_finite(probe))) error stop "large nonzero root"
    case ("damping", "crossing")
        ! Both reach the second solve with two normalized roots.
    case default
        error stop "unknown CI fixture mode"
    end select
    symmetry_block_count=1; csf_count=2; total_csf_count=2; orbital_count=1; selected_level_count=2
    highest_requested_level_index=2
    mixing_coefficient_storage_size=8; max_mcp_file_multipole_rank=1
    general_debug_flags=.false.; packed_block_symmetries=1
    allocate(csf_counts_by_block(1), eigenvector_counts_by_block(1), highest_selected_level_by_block(1), &
        csf_offsets_by_block(1), eigenvalue_offsets_by_block(1), mixing_offsets_by_block(1), mean_energy_by_block(1))
    allocate(requested_level_indices(2), mixing_damping_factors(2), csf_mixing_coefficients(8), shifted_eigenvalues(2))
    csf_counts_by_block=2; eigenvector_counts_by_block=2; highest_selected_level_by_block=2; csf_offsets_by_block=0
    eigenvalue_offsets_by_block=0; mixing_offsets_by_block=2
    requested_level_indices=[1,2]; mixing_damping_factors=[0.0_real64,0.5_real64]; csf_mixing_coefficients=99.0_real64
    if (fixture_mode == "crossing") mixing_damping_factors(2) = 1.0_real64
    if (fixture_mode == "damping") mixing_damping_factors(1) = 2.0_real64**54
    local_size = count([(mod(i-1,mpi_process_count)==mpi_rank, i=1,2)])
#ifdef CI_INDEXED
    allocate(indexed_input%sparse_positions(1),indexed_input%row_counts(1),indexed_input%column_counts(1))
    indexed_input%sparse_positions = 1
    indexed_input%row_counts = local_size
    indexed_input%column_counts = local_size
    open(newunit=indexed_input%unit,status="scratch",access="stream",form="unformatted")
    write(indexed_input%unit) [(i,i=1,local_size)],[(mpi_rank+1+(i-1)*mpi_process_count,i=1,local_size)]
#else
    allocate(mcp_input_units(30:33))
    do channel_suffix=30,33
        open(newunit=mcp_input_units(channel_suffix),status="scratch",form="unformatted")
        records=3
        if(channel_suffix==30) records=6
        do i=1,records
            write(mcp_input_units(channel_suffix)) 0
        end do
        if(channel_suffix==30) then
            write(mcp_input_units(channel_suffix)) "MCP",1,2
            write(mcp_input_units(channel_suffix)) local_size
            write(mcp_input_units(channel_suffix)) [(i,i=1,local_size)], [(mpi_rank+1+(i-1)*mpi_process_count,i=1,local_size)]
        else
            write(mcp_input_units(channel_suffix)) "MCP",1,2,0
            write(mcp_input_units(channel_suffix)) 0,0
        end if
    end do
#endif
    if(mpi_rank==0) then
        electron_count = 2
        loaded_csf_basis_id = repeat("0", 64)
        call open_mixing_stream("ci-damping.mix", mixing_output_unit, output_status)
        if (output_status /= 0) error stop "Cannot create mixing fixture"
    end if
    call matrix_step(.true.)
    ! With fcheck=all, the production allocation/zeroing must include IENDC(0).
    if (maxval(abs(csf_mixing_coefficients(3:6)-[1.0_real64,0.0_real64,0.0_real64,1.0_real64]))>tol) &
        error stop "FIRST must bypass damping"
    call matrix_step(.false.)
    if (fixture_mode /= "") error stop "zero damped root was accepted"
    if(.not.all(ieee_is_finite(csf_mixing_coefficients))) error stop "nonfinite damped roots"
    if (maxval(abs(csf_mixing_coefficients(3:6)-[0.6_real64,0.8_real64,0.8_real64,-0.6_real64]))>tol) &
        error stop "DDOT damping branch differs from analytic roots"
    if(abs(dot_product(csf_mixing_coefficients(3:4),csf_mixing_coefficients(5:6)))>tol) error stop "orthogonality"
    if(abs(sum(csf_mixing_coefficients(3:4)**2)-1.0_real64)>tol .or. &
        abs(sum(csf_mixing_coefficients(5:6)**2)-1.0_real64)>tol) &
        error stop "normalization"
    if (any(csf_mixing_coefficients(1:2) /= 99.0_real64) .or. &
        any(csf_mixing_coefficients(7:8) /= 99.0_real64)) error stop "block offset guards"
    mixing_damping_factors=0.0_real64
    call matrix_step(.false.)
    if (maxval(abs(csf_mixing_coefficients(3:6)-[0.6_real64,0.8_real64,-0.8_real64,0.6_real64]))>tol) &
        error stop "zero damping control"
    if(solves/=3) error stop "fixture did not execute three production calls"
    eigenvector_counts_by_block = 0
    call matrix_step(.true.)
    if (solves /= 3) error stop "unselected block reached the eigensolver"
    eigenvector_counts_by_block = 2
    call matrix_step(.true.)
    if (solves /= 4) error stop "selected block could not reuse the matrix storage"
    ! First damp the leading root only, then both. The second root must
    ! remain orthogonal even when it has no history contribution of its own.
    fixture_mode = "identity"
    do i = 0,1
        csf_mixing_coefficients(3:6) = [0.8_real64,0.6_real64,-0.6_real64,0.8_real64]
        mixing_damping_factors = [0.5_real64,0.5_real64*i]
        call matrix_step(.false.)
        if (.not. all(abs(csf_mixing_coefficients(3:6)-[3,1,-1,3]/sqrt(10.0_real64)) < tol)) &
            error stop "nonorthogonal roots after damping the first column"
    end do
    if(mpi_rank==0) then
        close(mixing_output_unit,status="delete")
        print *, "PASS: production FIRST / nonzero multi-root DDOT / zero damping"
    end if
#if defined(CI_INDEXED)
    close(indexed_input%unit)
#else
    do channel_suffix=30,33
        close(mcp_input_units(channel_suffix))
    end do
#endif
#ifdef CI_MPI
    call MPI_Finalize(mpi_error_code)
#endif
contains
    subroutine matrix_step(first)
        logical,intent(in)::first
#ifdef CI_MPI
        call solve_hamiltonian_blocks_mpi(first,davidson_options(),merge(0,1,first))
#else
        call solve_hamiltonian_blocks(first,davidson_options(),merge(0,1,first))
#endif
        if (allocated(hamiltonian_values) .or. allocated(matrix_partner_indices) .or. &
            allocated(stored_segment_end_offsets)) error stop "solve left live matrix storage"
    end subroutine matrix_step
end program ci_damping
