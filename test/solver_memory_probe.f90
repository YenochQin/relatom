! Explicit small array sizes and dimension-only overflow cases. No eigensolve.
program solver_memory_probe
    use iso_fortran_env, only: int64, real64
    use solver_dimensions, only: davidson_options
    use solver_memory
    use angular_solver_input, only: angular_input
    use mcdhf_solver_memory, only: mcdhf_block_plan,matrix_boundary,basis_boundary,release_block_matrix
    use mcdhf_initial_basis, only: valid_previous_basis, reuse_complete_basis
    use eigenstate_expansions, only: csf_mixing_coefficients
    implicit none (type, external)
    type(solver_requirements) :: plan,worker
    type(davidson_options) :: options
    real(real64) :: basis(36)
    character(4096) :: prefix
    integer :: rank
    integer(int64) :: total

    call get_command_argument(1,prefix)
    if (prefix == "objects") then
        block
            use sparse_hamiltonian_storage, only: hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices
            use angular_reader, only: row_loan
            use memory_ledger, only: memory_object
            type(row_loan) :: loan
            type(memory_object) :: indices,values
            integer :: status
            angular_input%block=1
            allocate(angular_input%current)
            angular_input%current%sparse_positions=20
            call angular_input%streaming%rows%request('reader_rows',0,1,80_int64)
            allocate(angular_input%current%row_indices(20),stat=status)
            call angular_input%streaming%rows%acquire(status,promised=80_int64)
            angular_input%current%row_indices=7
            call angular_input%streaming%rows%touch()
            call angular_input%borrow_row_indices(1,matrix_partner_indices,loan)
            call indices%request('matrix_indices',0,1,104_int64)
            allocate(stored_segment_end_offsets(0:12),stat=status)
            call indices%acquire(status)
            call values%request('matrix_values',0,1,160_int64)
            allocate(hamiltonian_values(20),stat=status)
            call values%acquire(status)
            call matrix_boundary("matrix_assembled",1,2,[0,6,11,20],192_int64)
            call basis_boundary(1,3,8,.true.,basis,basis(1:12),[1,2,3,4],[1,2])
            call release_block_matrix(1,2,192_int64,loan,values,indices)
            if (allocated(matrix_partner_indices)) error stop "retained row loan"
            if (any(angular_input%current%row_indices/=7)) error stop "lost reader rows"
            call angular_input%close()
        end block
        stop
    end if
    if (len_trim(prefix) > 0) then
        call check_serial_solver(solver_requirements(stage='fixture',assembly=100_int64),7,trim(prefix))
        print *, 'reached allocation boundary'
        stop
    end if
    options%direct_diagonalization_limit = 4
    options%initial_submatrix_order = 4
    options%extra_subspace_columns = 2
    total = 0
    do rank = 0,2
        total = total+local_packed_count(12,rank,3)
    end do
    if (total /= 78 .or. local_packed_count(12,1,3) /= 26 .or. local_packed_count(2,3,4) /= 0) error stop 1
    plan = ci_assembly_plan(12,2,3,.false.)
    worker = ci_assembly_plan(12,2,3,.true.)
    if (worker%shared <= 0 .or. worker%peak()+worker%shared /= plan%peak()) error stop 2
    plan = eigensolver_plan(12,3,2,ci_sparse,20_int64,options,.true.,.true.,.true.,.false.,.true.)
    if (plan%workspace /= 3288 .or. plan%limit /= 8 .or. plan%integers /= 236) error stop 3
    if (plan%matrix /= 344 .or. plan%packed /= 80 .or. plan%lapack /= 480) error stop 4
    if (plan%batches /= 576 .or. plan%diagnostics /= 288) error stop 5
    ! Matrix, workspace, diagonal, integer scratch, batches, reference, difference, Gram/eigen/work.
    if (plan%iteration /= 344+3288+96+236+576+288+768+768 .or. plan%peak() /= plan%iteration) error stop 6
    worker = eigensolver_plan(12,3,2,ci_sparse,20_int64,options,.true.,.false.,.true.,.false.,.true.)
    if (worker%limit /= 0 .or. worker%integers /= 0 .or. worker%workspace /= 312) error stop 7
    if (worker%lapack /= 0 .or. worker%matrix /= 344 .or. worker%iteration /= 344+312+96+576+288) error stop 8
    plan = eigensolver_plan(12,3,2,ci_dense,26_int64,options,.true.,.false.,.false.,.false.,.true.)
    if (plan%matrix /= 208 .or. plan%assembly /= 208+312+96+144 .or. plan%diagnostics /= 0) error stop 9
    plan = eigensolver_plan(12,3,2,ci_disk,0_int64,options,.false.,.true.,.false.,.false.,.true.)
    if (plan%matrix /= 0 .or. plan%initial /= 3288+236+96+80+480) error stop 10
    plan = eigensolver_plan(12,3,2,ci_disk,0_int64,options,.true.,.true.,.false.,.false.,.true.)
    if (plan%initial /= 3288+96+144+80+480) error stop 11
    plan = eigensolver_plan(4,3,2,ci_direct,0_int64,options,.false.,.true.,.false.,.false.,.false.)
    if (plan%initial /= 80+120+480 .or. plan%iteration /= 0 .or. plan%packed /= 0) error stop 12
    plan = eigensolver_plan(1,1,1,mcdhf_sparse,1_int64,options,.true.,.true.,.true.,.false.,.true.)
    if (plan%peak() /= 24 .or. plan%workspace /= 0) error stop 13
    plan = eigensolver_plan(huge(0),3,2,ci_sparse,1_int64,options,.true.,.false.,.false.,.false.,.true.)
    if (plan%peak() >= 0) error stop "worker missed owner overflow"
    plan = eigensolver_plan(12,3,2,ci_sparse,huge(0_int64),options,.false.,.true.,.false.,.false.,.true.)
    if (plan%peak() >= 0) error stop "sparse byte overflow"

    allocate(angular_input%file%blocks(1))
    angular_input%file%header%segment_capacity = 4
    associate(b=>angular_input%file%blocks(1))
        b%csf_count = 12
        b%local_columns = 3
        b%sparse_positions = 20
        b%group_count = 1
        b%contribution_count = 6
        b%data_offset = 16
        b%directory_offset = 192
        b%block_end = b%directory_offset+40
    end associate
    ! 96 B of rows and ends, 40 B of dictionary. Scratch holds one group,
    ! decoded and encoded segments and the bounded codec buffer.
    total = 16+storage_size(.true.)/8+12*4+11*4+7+16384
    plan = mcdhf_block_plan(1,3,2,options,2,.true.,.true.,.false.,.false.,.false.,.false.)
    if (plan%assembly /= 264+16+136+total .or. plan%initial /= 264+3288+136+80+480) error stop 14
    worker = mcdhf_block_plan(1,3,2,options,2,.true.,.false.,.true.,.false.,.false.,.false.)
    if (worker%initial /= 264+312+136 .or. worker%packed /= 0 .or. .not. worker%warm) error stop 15
    worker = mcdhf_block_plan(1,3,2,options,2,.true.,.false.,.false.,.false.,.false.,.false.,assess=.true.)
    if (worker%assembly/=plan%assembly.or.worker%results/=264+136+8*12) error stop "assessment image"
    if (worker%workspace/=0.or.worker%initial/=0.or.worker%iteration/=0) error stop "unexpected Davidson workspace"
    associate(b=>angular_input%file%blocks(1))
        b%contribution_count = 1024
        b%directory_offset = 16+104+12*1024
        b%block_end = b%directory_offset+40
        worker = mcdhf_block_plan(1,3,2,options,1,.true.,.false.,.true.,.false.,.false.,.false.)
        if (worker%assembly /= plan%assembly) error stop "payload charged as sparse"
        worker = mcdhf_block_plan(1,3,2,options,2,.false.,.true.,.true.,.false.,.false.,.false.)
        if (worker%assembly /= plan%assembly-16 .or. worker%matrix /= 264) error stop "serial extra columns"
    end associate
    angular_input%block = 1
    angular_input%current = angular_input%file%blocks(1)
    associate(b=>angular_input%current)
        allocate(b%row_indices(20),b%column_ends(4),b%channel_offsets(4),b%labels(1),b%canonical_index(1))
    end associate
    plan = mcdhf_block_plan(1,3,2,options,2,.true.,.true.,.true.,.false.,.false.,.false.)
    if (plan%assembly /= 264+16+total .or. plan%initial /= 264+3288) error stop "duplicate reader charge"
    plan = mcdhf_block_plan(1,3,2,options,0,.true.,.true.,.true.,.false.,.false.,.false.)
    if (plan%peak() >= 0) error stop "invalid read batch"
    allocate(csf_mixing_coefficients(36),source=0.0_real64)
    csf_mixing_coefficients([1,14,27]) = 1
    if (valid_previous_basis([1,3],3,12,0)) error stop "gapped warm basis"
    if (.not. valid_previous_basis([3,1,2],3,12,0)) error stop "complete warm basis"
    if (.not. reuse_complete_basis([3,1,2],3,12,0,basis,.true.)) error stop "validated warm copy"
    if (any(basis([2,15,25]) /= 1)) error stop "warm permutation"
end program
