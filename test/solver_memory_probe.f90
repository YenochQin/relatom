! Explicit small array sizes and dimension-only overflow cases. No eigensolve.
program solver_memory_probe
    use iso_fortran_env, only: int64, real64
    use solver_dimensions, only: davidson_options
    use solver_memory
    use angular_solver_input, only: angular_input
    use mcdhf_solver_memory, only: mcdhf_block_plan,matrix_boundary,basis_boundary
    use mcdhf_initial_basis, only: valid_previous_basis, reuse_complete_basis
    use eigenstate_expansions, only: csf_mixing_coefficients
    implicit none (type, external)
    type(solver_requirements) :: plan,worker,shadow
    type(davidson_options) :: options
    real(real64) :: basis(36)
    character(4096) :: prefix
    integer :: rank
    integer(int64) :: total

    call get_command_argument(1,prefix)
    if (prefix == "objects") then
        block
            use sparse_hamiltonian_storage, only: hamiltonian_values,stored_segment_end_offsets,matrix_partner_indices
            allocate(matrix_partner_indices(20),stored_segment_end_offsets(0:12),hamiltonian_values(20))
            call matrix_boundary("matrix_assembled",1,2,[0,6,11,20],192_int64)
            call basis_boundary(1,3,8,.true.,basis,basis(1:12),[1,2,3,4],[1,2])
            deallocate(matrix_partner_indices,stored_segment_end_offsets,hamiltonian_values)
            call matrix_boundary("matrix_released",1,2)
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
    if (plan%peak() /= 28 .or. plan%workspace /= 0) error stop 13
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
        b%contribution_count = 6
        b%directory_offset = 96
        b%data_offset = 152
    end associate
    plan = mcdhf_block_plan(1,3,2,options,2,.true.,.true.,.false.,.false.,.false.,.false.)
    if (plan%assembly /= 344+16+152+48+24+48 .or. plan%initial /= 344+3288+200+80+480) error stop 14
    worker = mcdhf_block_plan(1,3,2,options,2,.true.,.false.,.true.,.false.,.false.,.false.)
    if (worker%initial /= 344+312+200 .or. worker%packed /= 0 .or. .not. worker%warm) error stop 15
    worker = mcdhf_block_plan(1,3,2,options,2,.true.,.false.,.false.,.false.,.false.,.false.,assess=.true.)
    if (worker%assembly/=plan%assembly.or.worker%results/=344+200+8*12) error stop "assessment image"
    if (worker%workspace/=0.or.worker%initial/=0.or.worker%iteration/=0) error stop "unexpected Davidson workspace"
    angular_input%block = 1
    angular_input%current = angular_input%file%blocks(1)
    allocate(angular_input%values(4))
    plan = mcdhf_block_plan(1,3,2,options,2,.true.,.true.,.true.,.false.,.false.,.false.)
    if (plan%assembly /= 344+16+24+48 .or. plan%initial /= 344+3288) error stop "duplicate reader charge"
    ! Actual trailing-directory spans. The legacy estimate misses a
    ! directory for small files and counts the payload for large files.
    angular_input%block = 0
    deallocate(angular_input%values)
    associate(b=>angular_input%file%blocks(1))
        b%group_count = 1
        b%data_offset = 96
        b%directory_offset = 168
        b%block_end = 224
        plan = mcdhf_block_plan(1,3,2,options,2,.true.,.true.,.false.,.false.,.false.,.false.,shadow=shadow)
        if (plan%assembly /= 576 .or. shadow%assembly /= 628) error stop "directory omission"
        if (shadow%initial /= 344+3288+196+80+480) error stop "index residency"
        b%contribution_count = 1024
        b%directory_offset = 96+12*1024
        b%block_end = b%directory_offset+56
        plan = mcdhf_block_plan(1,3,2,options,2,.true.,.false.,.true.,.false.,.false.,.false.,shadow=shadow)
        if (shadow%assembly /= 628 .or. plan%assembly <= shadow%assembly) error stop "payload charged as sparse"
        if (shadow%initial /= 344+312+196 .or. shadow%limit /= 0) error stop "worker storage"
        plan = mcdhf_block_plan(1,3,2,options,2,.false.,.true.,.true.,.false.,.false.,.false.,shadow=shadow)
        if (shadow%assembly /= 612 .or. shadow%matrix /= 344) error stop "serial extra columns"
        b%block_end = b%directory_offset-1
        plan = mcdhf_block_plan(1,3,2,options,2,.false.,.true.,.true.,.false.,.false.,.false.,shadow=shadow)
        if (shadow%peak() >= 0) error stop "invalid directory accepted"
    end associate
    allocate(csf_mixing_coefficients(36),source=0.0_real64)
    csf_mixing_coefficients([1,14,27]) = 1
    if (valid_previous_basis([1,3],3,12,0)) error stop "gapped warm basis"
    if (.not. valid_previous_basis([3,1,2],3,12,0)) error stop "complete warm basis"
    if (.not. reuse_complete_basis([3,1,2],3,12,0,basis,.true.)) error stop "validated warm copy"
    if (any(basis([2,15,25]) /= 1)) error stop "warm permutation"
end program
