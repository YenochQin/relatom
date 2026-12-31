module isotope_direct_rows
    use iso_fortran_env, only: int64, real64, error_unit
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_memory_budget, only: coordinate_memory, open_memory_domain, close_memory_domain, memory_request, memory_grant
    use memory_snapshot, only: snapshot, group_identity, sample_memory, observation
    use memory_settings, only: memory_policy, read_memory_policy, auto_policy
    use memory_budget, only: unlimited
    use selected_level_indices, only: active_level_count
    use isotope_group_index, only: group_builder, integer_bytes, index_layout
    use application_config, only: cfg_text
    use isotope_row_storage, only: row_storage, publication_request, plan_index, private_peak
    implicit none (type, external)
    private
    public :: direct_rows,publication_request

    type, extends(row_storage) :: direct_rows
        integer :: report = 0
        logical :: traversing = .false.
        integer(int64) :: visits(2) = 0
    contains
        procedure :: initialize
        procedure :: next => counted_next
        procedure :: release
    end type
contains
    subroutine initialize(rows,need_one,need_sms,prefix)
        class(direct_rows), intent(inout) :: rows
        logical, intent(in) :: need_one,need_sms
        character(*), optional, intent(in) :: prefix
        type(index_layout) :: cost
        character(16) :: accounting
        character(32) :: reason
        logical :: shared_budget
        integer(int64) :: construction_limit,publication_deficit
        integer :: settings
        type(memory_policy) :: policy
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(snapshot) :: data
        type(group_identity) :: identity
        type(mpi_comm) :: domain
        type(group_builder) :: builder
        integer :: status, ranks, sizes(3), variant
        character(2) :: method
        integer(int64) :: budget, local_limit, peak, started, finished, rate

        rows%traversing = .true.
        rows%visits = 0
        call system_clock(started,rate)
        policy = read_memory_policy('RELATOM_ISOTOPE_INDEX_MIB',allow_zero=.true.)
        method = cfg_text("index_method","d1")
        variant = merge(2,1,method == "d2")
        accounting = cfg_text("index_budget","legacy")
        shared_budget = accounting == "shared"
        settings = variant+merge(4,0,shared_budget)+merge(8,0,need_one)+merge(16,0,need_sms)
        call open_memory_domain(domain,rows%report,policy%mode,policy%cap,settings)
        if (shared_budget .and. policy%mode /= auto_policy) &
            call fail_input_io_mpi(0,-1,"Shared isotope index budget requires auto policy")
        if (domain == mpi_comm_null) return
        call mpi_comm_size(domain,ranks,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Isotope index domain")
        if (ranks /= mpi_process_count .or. policy%cap == 0) then
            if (rows%report == 2 .and. mpi_rank == 0) write(error_unit,'(*(g0))') &
                "isotope layout budget=",trim(accounting)," method=",method," ranks=",mpi_process_count, &
                " active=F reason=",trim(merge("explicit_zero","domain_split ",policy%cap == 0))
            call close_memory_domain(domain)
            return
        end if
        call sample_memory(data,prefix=prefix,detail=rows%report == 2,identity=identity)
        ! Initial angular buffer and per-level SMS products remain to be allocated.
        request%mandatory = 10_int64*(6*integer_bytes+storage_size(0.0_real64)/8)
        if (need_sms) request%mandatory = request%mandatory + int(active_level_count,int64)*storage_size(0.0_real64)/8
        request%demand = huge(0_int64)
        call coordinate_memory(domain,data,identity,request,grant,'isotope-index',0)
        local_limit = merge(grant%elastic,0_int64,grant%job_ready)
        ! Conservatively fit the full mapping in every rank's share. The leader
        ! also covers construction, including simultaneous old and new buffers.
        call mpi_allreduce(local_limit,budget,1,mpi_integer8,mpi_min,domain,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Agree isotope index limit")
        if (policy%cap /= unlimited) budget = min(budget,policy%cap)
        ! Only rank zero allocates the builder. This second request replaces
        ! its comparison allowance. It does not add the two grants.
        construction_limit = budget
        if (shared_budget) then
            request%demand = merge(huge(0_int64),0_int64,mpi_rank == 0)
            call sample_memory(data,prefix=prefix,detail=rows%report == 2,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant,"isotope-build",0)
            construction_limit = merge(grant%elastic,0_int64,grant%job_ready)
            if (policy%cap /= unlimited) construction_limit = min(construction_limit,policy%cap)
        end if
        call plan_index(builder,domain,ranks,need_one,need_sms,variant,budget,construction_limit,policy%cap, &
            shared_budget,sizes)
        cost = builder%layout(ranks)
        peak = private_peak(builder,ranks)
        reason = "no_grant"
        if (construction_limit>0) reason = "no_complete_index"
        if (builder%words>0.and.cost%peak>0) reason = "over_limit"
        publication_deficit = 0
        if (sizes(1) > 0 .and. shared_budget) then
            ! The new snapshot already includes the live root builder. Only
            ! the shared table, one private heap per rank and the original
            ! angular buffer commitment are still outstanding. The domain
            ! charges the table once and checks every address-space mapping.
            request = publication_request(request%mandatory,sizes(2),sizes(3))
            call sample_memory(data,prefix=prefix,detail=rows%report == 2,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant,"isotope-publish",0)
            publication_deficit = grant%deficit
            if (.not. grant%job_ready) then
                reason = "publication_denied"
                sizes = 0
            end if
        end if
        if (sizes(1)>0) then
            call rows%install(builder,sizes,domain,ranks)
            reason = merge("active           ","allocation_failed",rows%indexed())
        end if
        call close_memory_domain(domain)
        if (rows%report == 2 .and. mpi_rank == 0) then
            write(error_unit,'(*(g0))') "isotope layout budget=",trim(accounting)," method=",method, &
                " reason=",trim(reason)," ranks=",ranks, &
                " active=",allocated(rows%heap)," one=",need_one," sms=",need_sms, &
                " legacy_share_B=",budget," root_limit_B=",construction_limit," build_peak_B=",cost%construction, &
                " publish_private_B=",cost%publish_private," shared_B=",cost%shared," heap_per_rank_B=",cost%heap, &
                " node_peak_B=",trim(observation(cost%peak))," publish_deficit_B=",publication_deficit
        end if
        if (rows%report > 0 .and. mpi_rank == 0) then
            call system_clock(finished)
            write(error_unit,'(*(g0))') 'isotope index active=',allocated(rows%heap),' groups=',builder%groups, &
                ' edges=',builder%edges,' degree=',builder%max_degree,' budget_B=',construction_limit, &
                ' peak_B=',trim(observation(merge(cost%peak,peak,shared_budget))), &
                ' largest=',builder%largest,' noncontiguous=',builder%split_groups, &
                ' method=',method,' deletions=',builder%deletions,' comparisons=',builder%comparisons, &
                ' build_s=',real(finished-started,real64)/rate
        end if
    end subroutine

    logical function counted_next(rows,row) result(found)
        class(direct_rows), intent(inout) :: rows
        integer, intent(out) :: row
        found = rows%row_storage%next(row)
        if (found.and.rows%report>0) rows%visits(rows%order) = rows%visits(rows%order)+1
    end function

    subroutine release(rows)
        class(direct_rows), intent(inout) :: rows
        integer(int64) :: totals(2), started, finished, rate
        if (.not. rows%traversing) return
        rows%traversing = .false.
        if (rows%report == 2) write(error_unit,'(*(g0))') "isotope traversal rank=",mpi_rank, &
            " indexed=",allocated(rows%heap)," one=",rows%visits(1)," sms=",rows%visits(2)
        if (.not. allocated(rows%heap)) return
        if (rows%report > 0) then
            call mpi_reduce(rows%visits,totals,2,mpi_integer8,mpi_sum,0,mpi_comm_world)
            call system_clock(started,rate)
        end if
        call rows%row_storage%release()
        if (rows%report > 0 .and. mpi_rank == 0) then
            call system_clock(finished)
            write(error_unit,'(*(g0))') 'isotope rows one=',totals(1),' sms=',totals(2), &
                ' release_s=',real(finished-started,real64)/rate
        end if
        rows%visits = 0
    end subroutine
end module isotope_direct_rows
