! Exercise the RCI block solver with a shifted tridiagonal Hamiltonian of known spectrum.
program rci_storage
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use, intrinsic :: iso_fortran_env, only: int8, int64, real64, output_unit
    use solver_dimensions, only: davidson_options
#ifdef CHECK_MPI
    use solver_dimensions, only: read_options => read_davidson_options
#else
    use solver_dimensions, only: read_options => read_davidson_options
#endif
    use calculation_file_units, only: summary_output_unit
    use rci_restart_records, only: write_matrix_header, write_matrix_row
    use ci_restart_units, only: restart_matrix_unit
    use csf_coupling_data, only: csf_angular_codes
    use diagonalize_hamiltonian_block_interface, only: diagonalize_hamiltonian_block
    use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
    use grasp_parameters, only: csf_angular_code_count, csf_total_j_slot, csf_parity_slot
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count, highest_active_level_index, active_level_indices
    use sparse_hamiltonian_storage, only: stored_matrix_element_count
#ifdef CHECK_MPI
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_size, mpi_comm_world, &
        mpi_rank, mpi_process_count, mpi_allreduce, mpi_integer8, mpi_max
#endif
    implicit none (type, external)

    type(davidson_options) :: options
    integer, parameter :: order = 12, roots(*) = [1, 3]
    real(real64), parameter :: diagonal = -4.0_real64, coupling = -0.5_real64
    real(real64) :: matrix(order,order), angle, energy, matrix_norm, phase
    real(real64) :: expected(order), vectors(order,size(roots)), values(order)
    real(real64) :: energy_error, residual, coefficient_error, gram_error
    integer :: column, row, first, indices(order), entries, root, j_code, parity, memory_limit, read_status
#ifdef CHECK_MPI
    integer :: status
    integer(int64) :: max_rank_entries
#else
    integer, parameter :: mpi_rank = 0, mpi_process_count = 1
#endif
    character(16) :: storage
    character(80) :: summary_line
    character(:), allocatable :: storage_message

#ifdef CHECK_MPI
    call mpi_init(status)
    call mpi_comm_rank(mpi_comm_world, mpi_rank, status)
    call mpi_comm_size(mpi_comm_world, mpi_process_count, status)
#endif
    block
        character(16) :: variant
        call get_command_argument(2,variant)
        if (variant=="compact") call install_config("ci-solver","davidson_profile"//nul//"compact"//nul)
    end block
    call read_options(options)
    call get_command_argument(1, storage)
    if (mpi_rank==0.and.storage=="boundary") then
        write(*,'(2a,2(a,i0))') "Davidson profile=",merge("compact","default",options%extra_subspace_columns==40), &
            " direct_limit=",options%direct_diagonalization_limit," initial_order=",options%initial_submatrix_order
    end if
    if (storage == "products") then
        call check_products()
#ifdef CHECK_MPI
        call mpi_finalize(status)
#endif
        stop
    end if
    if (storage == "span" .or. storage == "selection" .or. storage == "boundary") then
        if (storage == "span") then
            call check_diagonal_block([1,4], 4)
        else if (storage == "boundary") then
            call check_diagonal_block([3,1],block_order=1999)
            call check_diagonal_block([1],block_order=2000)
            call check_diagonal_block([3,1],block_order=2001)
            call check_diagonal_block([2,1],block_order=2001,disk=.true.)
            call check_diagonal_block([4,1],block_order=3066)
            call check_diagonal_block([2,1],block_order=4131)
            call check_diagonal_block([3,1],block_order=1999)
        else
            call check_diagonal_block([2,1], 5)
            call check_diagonal_block([2,1], 2)
            call check_diagonal_block([3,1], 3)
            call check_diagonal_block([3,1,2], 3)
            call check_diagonal_block([3,1], 3, disk=.true.)
        end if
        if (mpi_rank == 0) print *, "PASS CI root ",trim(storage)
#ifdef CHECK_MPI
        call mpi_finalize(status)
#endif
        stop
    end if
    memory_limit = huge(memory_limit)
    select case (storage)
    case ("disk")
        memory_limit = 0
        storage_message = "matrix stored on disc"
    case ("sparse")
#ifdef CHECK_MPI
        storage_message = "sparse matrix stored in memory"
#else
        storage_message = "matrix stored in sparse representation"
#endif
    case ("dense")
        storage_message = "full matrix stored"
    case default
        error stop "Unknown RCI storage test"
    end select

    options%direct_diagonalization_limit = 3
    options%initial_submatrix_order = 3
    csf_count = order
    allocate(csf_angular_codes(csf_angular_code_count,order), source=0_int8)
    csf_angular_codes(csf_total_j_slot,:) = 1
    csf_angular_codes(csf_parity_slot,:) = 1
    active_level_count = size(roots)
    highest_active_level_index = maxval(roots)
    allocate(active_level_indices(size(roots)), source=roots)
    hamiltonian_energy_shift = diagonal
    matrix = 0.0_real64
    matrix(1,1) = diagonal
    do column = 2, order
        matrix(column,column) = diagonal
        matrix(column-1,column) = coupling
        matrix(column,column-1) = coupling
    end do
    matrix_norm = norm2(reshape(matrix, [order**2]))

    open(newunit=summary_output_unit, status="scratch", form="formatted")
    open(newunit=restart_matrix_unit, status="scratch", access="stream",form="unformatted")
    write(restart_matrix_unit) "preceding block"
    call write_matrix_header(restart_matrix_unit,order,order,mpi_rank,mpi_process_count)
    stored_matrix_element_count = 0_int64
    do column = mpi_rank + 1, order, mpi_process_count
        first = max(1, column-1)
        ! Store explicit zeros to exercise the packed dense path with the same operator.
        if (storage == "dense") first = 1
        entries = column - first + 1
        values(:entries) = matrix(first:column,column)
        indices(:entries) = [(row, row=first,column)]
        call write_matrix_row(restart_matrix_unit,1,column,entries,0.0_real64,values,indices)
        stored_matrix_element_count = stored_matrix_element_count + entries
    end do
#ifdef CHECK_MPI
    call mpi_allreduce(stored_matrix_element_count, max_rank_entries, 1, mpi_integer8, mpi_max, mpi_comm_world, status)
    call diagonalize_hamiltonian_block(j_code, parity, max_rank_entries, options, memory_limit)
#else
    call diagonalize_hamiltonian_block(j_code, parity, options, memory_limit)
#endif
#ifdef CHECK_MPI
    ! Save the oriented columns used by prerun weighting. Re-enter the same
    ! block after all diagnostic reads and verify the final stream position.
    block
        real(real64) :: previous(order*size(roots))
        character(12) :: next_record
        previous = csf_mixing_coefficients
        deallocate(shifted_eigenvalues,csf_mixing_coefficients)
        write(restart_matrix_unit) "next block  "
        ! The absolute read must work even from beyond the current block.
        call diagonalize_hamiltonian_block(j_code, parity, max_rank_entries, options, memory_limit)
        read(restart_matrix_unit) next_record
        if (next_record /= "next block") error stop "CI restart cursor"
        if (maxval(abs(previous-csf_mixing_coefficients)) > 1.e-8_real64) error stop "prerun coefficients"
    end block
#endif
    if (mpi_rank == 0) then
        rewind(summary_output_unit)
        do
            read(summary_output_unit, "(a)", iostat=read_status) summary_line
            if (read_status /= 0) error stop "Expected RCI storage branch absent from solver summary"
            if (index(summary_line, storage_message) > 0) exit
        end do
    end if
    if (j_code /= 1 .or. parity /= 1) error stop "Wrong RCI symmetry"
    vectors = reshape(csf_mixing_coefficients, shape(vectors))
    do root = 1, size(roots)
        angle = roots(root)*acos(-1.0_real64)/(order+1)
        expected = [(sin(row*angle), row=1,order)] * sqrt(2.0_real64/(order+1))
        energy = shifted_eigenvalues(root) + hamiltonian_energy_shift
        energy_error = abs(energy - (diagonal + 2*coupling*cos(angle)))
        phase = sign(1.0_real64, dot_product(vectors(:,root),expected))
        coefficient_error = maxval(abs(vectors(:,root) - phase*expected))
        residual = norm2(matmul(matrix,vectors(:,root))-energy*vectors(:,root)) / &
            ((matrix_norm+abs(energy))*norm2(vectors(:,root)))
        if (mpi_rank == 0) write(output_unit, '(a,a,i0,3(a,es10.3))') trim(storage), " root ", roots(root), &
            " energy error ", energy_error, " residual ", residual, " coefficient error ", coefficient_error
        if (.not. (energy_error <= 1.0e-10_real64 .and. coefficient_error <= 1.0e-8_real64 .and. &
            residual <= 1.0e-10_real64)) error stop "Wrong RCI eigenpair"
    end do
    gram_error = maxval(abs(matmul(transpose(vectors),vectors) - reshape([1,0,0,1],[2,2])))
    if (.not. (gram_error <= 1.0e-12_real64)) error stop "RCI eigenvectors are not orthonormal"
    close(restart_matrix_unit)
    close(summary_output_unit)
#ifdef CHECK_MPI
    call mpi_finalize(status)
#endif
    if (mpi_rank == 0) write(output_unit,'(a,es10.3)') "PASS RCI storage, orthogonality error ", gram_error
contains
    ! Two exact products check storage and reduction independently of the
    ! eigensolver. With four ranks the fourth file has only a block header.
    subroutine check_products()
        use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets, matrix_partner_indices
        use multiply_sparse_hamiltonian_interface, only: packed_product => multiply_sparse_hamiltonian
        use multiply_restart_hamiltonian_interface, only: disk_product => multiply_restart_hamiltonian
#ifdef CHECK_MPI
        use mpi_sparse_matrix_product, only: sparse_product => multiply_mpi_sparse_matrix
#else
        use sparse_symmetric_matvec, only: sparse_product => multiply_sparse_symmetric_matrix
#endif
        integer, parameter :: n=3
        real(real64), parameter :: operator(n,n) = reshape([2,-1,0,-1,3,1,0,1,4],[n,n])
        real(real64), parameter :: trial(n,2) = reshape([1,2,3,-1,0,2],[n,2])
        real(real64), parameter :: image(n,2) = reshape([0,8,14,-2,3,8],[n,2])
        real(real64) :: result(n,2), stored(n)
        integer(int64), parameter :: expected_bits(*) = transfer(image,[0_int64])
        integer :: j, k, start, finish, length

        length = 0
        do j = mpi_rank+1,n,mpi_process_count
            length = length+j
        end do
        allocate(hamiltonian_values(length),matrix_partner_indices(length),stored_segment_end_offsets(0:n))
        stored_segment_end_offsets = 0
        hamiltonian_energy_shift = -4
        open(newunit=restart_matrix_unit,status="scratch",access="stream",form="unformatted")
        call write_matrix_header(restart_matrix_unit,n,n,mpi_rank,mpi_process_count)
        finish = 0
        do j = mpi_rank+1,n,mpi_process_count
            start = finish+1
            finish = finish+j
            stored_segment_end_offsets(j) = finish
            hamiltonian_values(start:finish) = operator(:j,j)
            matrix_partner_indices(start:finish) = [(k,k=1,j)]
            stored(:j) = operator(:j,j)
            stored(j) = stored(j)+hamiltonian_energy_shift
            call write_matrix_row(restart_matrix_unit,1,j,j,0.0_real64,stored,matrix_partner_indices(start:finish))
        end do
        write(output_unit,'(3(a,i0))') "shard rank=",mpi_rank," entries=",length," stride=",mpi_process_count
        result = -99
        call sparse_product(n,2,trial,result)
        if (any(transfer(result,[0_int64]) /= expected_bits)) error stop "sparse product"
        result = -99
        call packed_product(n,2,trial,result)
        if (any(transfer(result,[0_int64]) /= expected_bits)) error stop "packed product"
        result = -99
        do j = 1,2
            call disk_product(n,2,trial,result)
            if (any(transfer(result,[0_int64]) /= expected_bits)) error stop "disk product"
        end do
        close(restart_matrix_unit)
        deallocate(hamiltonian_values,matrix_partner_indices,stored_segment_end_offsets)
    end subroutine

    ! Distinct diagonal entries have exact eigenpairs (j,e_j).
    subroutine check_diagonal_block(indices_to_keep, leading, block_order, disk)
        integer, intent(in) :: indices_to_keep(:)
        logical, optional, intent(in) :: disk
        integer, optional, intent(in) :: leading, block_order
        type(davidson_options) :: settings
        integer :: n
        integer :: j, level, offset, capacity
        real(real64), allocatable :: reference(:)

        settings = options
        if (present(leading)) then
            settings%direct_diagonalization_limit = leading
            settings%initial_submatrix_order = leading
        end if
        n = 5
        if (present(block_order)) n = block_order
        allocate(reference(n))

        capacity = huge(0)
        if (present(disk)) then
            if (disk) capacity = 0
        end if
        csf_count = n
        allocate(csf_angular_codes(csf_angular_code_count,n),source=0_int8)
        csf_angular_codes(csf_total_j_slot,:) = 1
        csf_angular_codes(csf_parity_slot,:) = 1
        active_level_count = size(indices_to_keep)
        highest_active_level_index = maxval(indices_to_keep)
        allocate(active_level_indices(active_level_count),source=indices_to_keep)
        hamiltonian_energy_shift = 3
        open(newunit=summary_output_unit,status="scratch",form="formatted")
        open(newunit=restart_matrix_unit,status="scratch",access="stream",form="unformatted")
        call write_matrix_header(restart_matrix_unit,n,n,mpi_rank,mpi_process_count)
        stored_matrix_element_count = 0
        do j = mpi_rank+1,n,mpi_process_count
            call write_matrix_row(restart_matrix_unit,1,j,1,0.0_real64,[real(j,real64)],[j])
            stored_matrix_element_count = stored_matrix_element_count+1
        end do
#ifdef CHECK_MPI
        call mpi_allreduce(stored_matrix_element_count,max_rank_entries,1,mpi_integer8,mpi_max,mpi_comm_world,status)
        call diagonalize_hamiltonian_block(j_code,parity,max_rank_entries,settings,capacity)
#else
        call diagonalize_hamiltonian_block(j_code,parity,settings,capacity)
#endif
        do level = 1,active_level_count
            j = indices_to_keep(level)
            reference = 0
            reference(j) = 1
            offset = (level-1)*n
            if (.not.(abs(shifted_eigenvalues(level)+hamiltonian_energy_shift-j) < 1.e-10_real64)) &
                error stop "wrong diagonal root energy"
            if (.not.(norm2(csf_mixing_coefficients(offset+1:offset+n)-reference) < 1.e-10_real64)) &
                error stop "wrong diagonal root vector"
        end do
        close(summary_output_unit)
        close(restart_matrix_unit)
        deallocate(active_level_indices,csf_angular_codes,shifted_eigenvalues,csf_mixing_coefficients)
    end subroutine
end program rci_storage
