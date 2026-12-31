! Additional allocations at solver boundaries. The stage maxima must not be summed.
module solver_allocations
    use iso_fortran_env, only: int64
    use solver_dimensions, only: davidson_options, davidson_workspace_size
    use memory_budget, only: checked_add, checked_product, remaining, invalid
    use memory_settings, only: read_policy_mode, report_policy
    use mixing_file_format, only: coefficient_buffer_capacity
    use grasp_parameters, only: max_orbitals, csf_angular_code_count
    implicit none (type, external)
    private
    integer, parameter, public :: mcdhf_sparse=-1, ci_direct=0, ci_disk=1, ci_sparse=2, ci_dense=3
    public :: prepare_solver, finish_solver, ci_assembly_plan, local_packed_count
    public :: solver_policy, mixing_write_bytes

    type, public :: solver_layout
        character(24) :: stage = 'workspace'
        integer :: roots=0, limit=0
        logical :: warm=.false.
        integer(int64) :: matrix=0, workspace=0, integers=0, batches=0, packed=0, lapack=0
        integer(int64) :: assembly=0, initial=0, iteration=0, results=0, shared=0
    contains
        procedure :: peak
    end type

    ! Consecutive phases reuse the same storage. A simultaneous session
    ! is charged during the solve and while publishing the result.
    type, public :: solve_shape
        logical :: active=.false.,ci,parallel,owner
        integer :: n,levels,limit,width
        integer(int64) :: diagonal,base,iteration_extra=0,session=0,retained_session=0
    end type
contains
    pure integer(int64) function peak(self)
        class(solver_layout), intent(in) :: self
        peak = invalid
        if (min(self%assembly,self%initial,self%iteration,self%results,self%shared) < 0) return
        peak = max(self%assembly,self%initial,self%iteration,self%results)
    end function

    ! Sum one-based triangular column lengths owned by the cyclic rank.
    pure integer(int64) function local_packed_count(n,rank,ranks) result(entries)
        integer, intent(in) :: n,rank,ranks
        integer(int64) :: columns
        entries = invalid
        if (n < 1 .or. rank < 0 .or. rank >= ranks) return
        entries = 0
        if (rank >= n) return
        columns = 1+(n-1-rank)/ranks
        entries = columns*(2_int64*(rank+1_int64)+(columns-1)*ranks)/2
    end function

    pure integer(int64) function mixing_write_bytes(n,levels) result(bytes)
        integer, intent(in) :: n,levels
        ! Absolute energies, packed level records and TRANSFER's coefficient chunk.
        bytes = 24_int64*levels+8_int64*min(int(n,int64)*levels,int(coefficient_buffer_capacity,int64))
    end function

    pure function ci_assembly_plan(n,levels,orbitals,parallel) result(plan)
        integer, intent(in) :: n,levels,orbitals
        logical, intent(in) :: parallel
        type(solver_layout) :: plan
        integer(int64) :: descriptors
        plan%stage = 'ci_assembly'
        plan%assembly = invalid
        if (n < 1 .or. min(levels,orbitals) < 0) return
        descriptors = (4_int64*max_orbitals+csf_angular_code_count)*n
        ! Self energies, occupations, root indices and one restart/assembly row.
        plan%assembly = 8_int64*(int(n,int64)+orbitals)+4_int64*levels+12_int64*n+320
        if (parallel) then
            plan%shared = descriptors
        else
            plan%assembly = plan%assembly+descriptors
        end if
    end function

    pure subroutine prepare_solver(plan,shape,n,roots,levels,storage,entries,options,parallel,owner,warm)
        type(solver_layout), intent(out) :: plan
        type(solve_shape), intent(out) :: shape
        integer, intent(in) :: n,roots,levels,storage
        integer(int64), intent(in) :: entries
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,warm
        integer :: count,order,limit,width
        integer(int64) :: diagonal,row,base,initial_extra
        logical :: ci
        character(16), parameter :: names(-1:3) = [character(16) :: 'mcdhf_sparse','ci_direct','ci_disk','ci_sparse','ci_packed']

        plan%assembly = invalid
        if (storage < mcdhf_sparse .or. storage > ci_dense) return
        plan%stage = names(storage)
        plan%roots = roots
        ci = storage /= mcdhf_sparse
        if (n < 1 .or. roots < 1 .or. levels < 1 .or. levels > roots .or. entries < 0) return
        order = options%initial_order(n)
        if (roots > order) return
        ! The packed initializers and BLAS interfaces use default-integer offsets.
        if (local_packed_count(order,0,1) > huge(0)) return
        if (.not. parallel .and. storage /= ci_direct .and. 2*local_packed_count(order,0,1) > huge(0)) return
        limit = options%subspace_limit(n,roots)
        if (ci .and. ((storage == ci_direct) .neqv. (limit == 0))) return
        ! Validate the owner's offsets on every rank before sizing a worker.
        count = davidson_workspace_size(n,roots,limit)
        if (count == 0) return
        plan%limit = merge(limit,0,owner)
        if (.not. owner) count = davidson_workspace_size(n,roots,0)
        if (count == 0) return
        plan%workspace = 8_int64*count
        select case(storage)
        case(mcdhf_sparse)
            ! Partner indices stay charged to the angular reader throughout the loan.
            plan%matrix = checked_add(checked_product(8_int64,entries),8_int64*(n+1_int64))
        case(ci_sparse)
            plan%matrix = checked_add(checked_product(12_int64,entries),8_int64*(n+1_int64))
        case(ci_dense)
            plan%matrix = checked_product(8_int64,entries)
        case(ci_direct)
            plan%matrix = checked_product(8_int64,local_packed_count(n,0,1))
        end select
        if (plan%matrix < 0) return
        if (n == 1 .and. (.not. ci .or. .not. parallel)) then
            plan%workspace = 0
            if (ci) plan%matrix = 0
            plan%assembly = plan%matrix
            if (ci) plan%results = 16+mixing_write_bytes(n,levels)
            return
        end if
        diagonal = merge(8_int64*n,0_int64,limit > 0 .or. (ci .and. parallel))
        row = 12_int64*n
        plan%assembly = plan%matrix
        if (ci .and. parallel) then
            plan%assembly = checked_add(plan%matrix,plan%workspace+diagonal+row)
        else if (storage == ci_direct .or. storage == ci_dense) then
            plan%assembly = checked_add(plan%matrix,diagonal+row)
        end if
        base = checked_add(plan%matrix,plan%workspace)
        if (base < 0) then
            plan%assembly = invalid
            return
        end if
        plan%warm = warm .and. .not. ci .and. limit > 0
        if (.not. plan%warm .and. n > 1) then
            if (storage /= ci_direct) plan%packed = checked_product(8_int64,local_packed_count(order,0,1))
            ! DSPEVX: values, eigenvectors, 8*order reals and 6*order integers.
            if (owner) plan%lapack = 96_int64*order+8_int64*order*roots
        end if
        if (limit > 0 .and. owner) plan%integers = 4_int64*(7_int64*limit+roots)
        initial_extra = plan%lapack
        if (storage == ci_disk) then
            ! Serial releases the row buffers before DSPEVX. MPI retains them.
            initial_extra = merge(row+initial_extra,max(row,initial_extra),parallel)
        end if
        if (ci) initial_extra = initial_extra+diagonal
        if (ci .and. .not. parallel) initial_extra = initial_extra+plan%integers
        plan%initial = checked_add(base,checked_add(plan%packed,initial_extra))
        shape%active = .true.
        shape%n=n
        shape%levels=levels
        shape%base=base
        shape%diagonal=diagonal
        shape%limit=limit
        shape%ci=ci
        shape%parallel=parallel
        shape%owner=owner
        if (limit > 0) then
            width = options%expansion_width(roots,storage == ci_disk)
            shape%width=max(roots,width)
            shape%session=8_int64*n*shape%width
            if (parallel) then
                plan%batches=2*shape%session
                shape%retained_session=shape%session
            end if
            shape%iteration_extra=merge(row,0_int64,storage==ci_disk)
        end if
    end subroutine

    pure subroutine finish_solver(plan,shape)
        type(solver_layout), intent(inout) :: plan
        type(solve_shape), intent(in) :: shape
        integer(int64) :: retained
        if (.not.shape%active) return
        if (shape%limit>0) plan%iteration = checked_add(shape%base,shape%diagonal+plan%integers+plan%batches/2 &
            +shape%retained_session+shape%iteration_extra)
        if (shape%ci) then
            retained = 8_int64*(shape%n+1_int64)*shape%levels
            plan%results = plan%workspace+retained
            if (shape%parallel) plan%results = plan%results+shape%diagonal+shape%retained_session
            if (shape%owner) plan%results = max(plan%results,retained+mixing_write_bytes(shape%n,shape%levels))
        end if
    end subroutine

    integer function solver_policy()
        ! Report by default until broad numerical and platform acceptance (I6).
        solver_policy = read_policy_mode(report_policy)
    end function

end module solver_allocations
