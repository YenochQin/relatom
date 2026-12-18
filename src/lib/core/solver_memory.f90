! Additional allocations at solver boundaries. The stage maxima must not be summed.
module solver_memory
    use iso_fortran_env, only: int64, error_unit
    use solver_dimensions, only: davidson_options, davidson_workspace_size
    use memory_budget, only: checked_add, checked_product, remaining, invalid
    use memory_settings, only: read_policy_mode, report_policy, observed_room
    use mixing_file_format, only: coefficient_buffer_capacity
    use memory_snapshot, only: observation
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: max_orbitals, csf_angular_code_count
    implicit none (type, external)
    private
    integer, parameter, public :: mcdhf_sparse=-1, ci_direct=0, ci_disk=1, ci_sparse=2, ci_dense=3
    public :: eigensolver_plan, ci_assembly_plan, local_packed_count, check_serial_solver, report_solver
    public :: solver_policy, solver_report, mixing_write_bytes

    type, public :: solver_requirements
        character(24) :: stage = 'workspace'
        integer :: roots=0, limit=0
        logical :: warm=.false.
        integer(int64) :: matrix=0, workspace=0, integers=0, batches=0, diagnostics=0, packed=0, lapack=0
        integer(int64) :: assembly=0, initial=0, iteration=0, results=0, shared=0
    contains
        procedure :: peak
    end type
contains
    pure integer(int64) function peak(self)
        class(solver_requirements), intent(in) :: self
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
        type(solver_requirements) :: plan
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

    pure function eigensolver_plan(n,roots,levels,storage,entries,options,parallel,owner,checks,warm,report) result(plan)
        integer, intent(in) :: n,roots,levels,storage
        integer(int64), intent(in) :: entries
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,checks,warm,report
        type(solver_requirements) :: plan
        integer :: count,order,limit,width,checked_columns
        integer(int64) :: diagonal,row,base,initial_extra,iteration_extra,delta,gram,retained,session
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
        case(mcdhf_sparse,ci_sparse)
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
        if (limit > 0) then
            width = options%expansion_width(roots,storage == ci_disk)
            session = 8_int64*n*max(roots,width)
            if (parallel) plan%batches = 2*session
            iteration_extra = merge(row,0_int64,storage == ci_disk)
            if (parallel .and. checks) then
                plan%diagnostics = session
                if (owner) then
                    ! The before-restart check can inspect the whole subspace.
                    checked_columns = merge(limit,max(roots,width),limit < n)
                    delta = 8_int64*n*checked_columns
                    gram = 8_int64*checked_columns*(checked_columns+4_int64)
                    if (checked_columns == 1) gram = 0
                    iteration_extra = delta+max(gram,iteration_extra)
                end if
            end if
            if (owner .and. (report .or. checks)) iteration_extra = max(iteration_extra,16_int64*n)
            plan%iteration = checked_add(base,diagonal+plan%integers+plan%batches+plan%diagnostics+iteration_extra)
        end if
        if (ci) then
            retained = 8_int64*(n+1_int64)*levels
            ! MPI session input and reference live until the block routine returns.
            plan%results = plan%workspace+retained
            if (parallel) plan%results = plan%results+diagonal+plan%batches/2+plan%diagnostics
            if (owner) plan%results = max(plan%results,retained+mixing_write_bytes(n,levels))
        end if
    end function

    integer function solver_policy()
        ! Report by default until broad numerical and platform acceptance (I6).
        solver_policy = read_policy_mode(report_policy)
    end function

    logical function solver_report()
        character(16) :: value
        integer :: status
        call get_environment_variable('RELATOM_MEMORY_REPORT',value,status=status)
        solver_report = status == 0 .and. (value == 'summary' .or. value == 'detail')
    end function

    subroutine report_solver(plan,block,rank,available,deficit,source)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block,rank
        integer(int64), intent(in) :: available,deficit
        character(*), intent(in) :: source
        write(error_unit,'(*(g0))') 'memory stage=',trim(plan%stage),' rank=',rank,' block=',block, &
            ' roots=',plan%roots,' limit=',plan%limit,' warm=',plan%warm,' matrix_B=',plan%matrix, &
            ' workspace_B=',plan%workspace,' integers_B=',plan%integers,' batches_B=',plan%batches, &
            ' diagnostic_B=',plan%diagnostics,' packed_B=',plan%packed,' lapack_B=',plan%lapack, &
            ' assembly_B=',plan%assembly,' initial_B=',plan%initial,' iteration_B=',plan%iteration, &
            ' results_B=',plan%results,' private_peak_B=',plan%peak(),' shared_B=',plan%shared, &
            ' available_B=',trim(observation(available)),' deficit_B=',trim(observation(deficit)),' source=',trim(source)
        flush(error_unit)
    end subroutine

    subroutine check_serial_solver(plan,block,prefix)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block
        character(*), optional, intent(in) :: prefix
        integer :: policy
        integer(int64) :: room,needed,deficit
        character(24) :: source
        needed = checked_add(plan%peak(),plan%shared)
        if (needed < 0) call fail_file_io('Solver preflight',0,'Invalid dimensions or workspace overflow',block)
        policy = solver_policy()
        if (policy == report_policy .and. .not. solver_report()) return
        room = observed_room(source=source,prefix=prefix)
        deficit = remaining(needed,room)
        if (solver_report() .or. deficit /= 0) call report_solver(plan,block,0,room,deficit,source)
        if (deficit > 0 .and. policy /= report_policy) &
            call fail_file_io('Solver preflight',0,'Insufficient memory for '//trim(plan%stage),block)
    end subroutine
end module solver_memory
