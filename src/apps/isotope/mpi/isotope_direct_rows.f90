module isotope_direct_rows
    use iso_fortran_env, only: int64, real64
    use mpi_f08
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank, mpi_process_count
    use mpi_memory_budget, only: coordinate_memory, open_cache_domain, close_memory_domain, memory_request, memory_grant
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    use memory_settings, only: memory_policy, read_memory_policy, auto_policy
    use memory_budget, only: unlimited
    use selected_level_indices, only: active_level_count
    use isotope_group_index, only: group_builder, integer_bytes
    use application_config, only: cfg_text
    use isotope_row_storage, only: row_storage, publication_request, plan_index
    implicit none (type, external)
    private
    public :: direct_rows,publication_request

    type, extends(row_storage) :: direct_rows
    contains
        procedure :: initialize
    end type
contains
    subroutine initialize(rows,need_one,need_sms)
        class(direct_rows), intent(inout) :: rows
        logical, intent(in) :: need_one,need_sms
        character(16) :: accounting
        logical :: shared_budget
        integer(int64) :: construction_limit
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
        integer(int64) :: budget, local_limit

        policy = read_memory_policy('RELATOM_ISOTOPE_INDEX_MIB',allow_zero=.true.)
        method = cfg_text("index_method","d1")
        variant = merge(2,1,method == "d2")
        accounting = cfg_text("index_budget","legacy")
        shared_budget = accounting == "shared"
        settings = variant+merge(4,0,shared_budget)+merge(8,0,need_one)+merge(16,0,need_sms)
        call open_cache_domain(domain,policy%mode,policy%cap,settings)
        if (shared_budget .and. policy%mode /= auto_policy) &
            call fail_input_io_mpi(0,-1,"Shared isotope index budget requires auto policy")
        if (domain == mpi_comm_null) return
        call mpi_comm_size(domain,ranks,status)
        if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Isotope index domain")
        if (ranks /= mpi_process_count .or. policy%cap == 0) then
            call close_memory_domain(domain)
            return
        end if
        call sample_memory(data,identity=identity)
        ! Initial angular buffer and per-level SMS products remain to be allocated.
        request%mandatory = 10_int64*(6*integer_bytes+storage_size(0.0_real64)/8)
        if (need_sms) request%mandatory = request%mandatory + int(active_level_count,int64)*storage_size(0.0_real64)/8
        request%demand = huge(0_int64)
        call coordinate_memory(domain,data,identity,request,grant)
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
            call sample_memory(data,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant)
            construction_limit = merge(grant%elastic,0_int64,grant%job_ready)
            if (policy%cap /= unlimited) construction_limit = min(construction_limit,policy%cap)
        end if
        call plan_index(builder,domain,ranks,need_one,need_sms,variant,budget,construction_limit,policy%cap, &
            shared_budget,sizes)
        if (sizes(1) > 0 .and. shared_budget) then
            ! The new snapshot already includes the live root builder. Only
            ! the shared table, one private heap per rank and the original
            ! angular buffer commitment are still outstanding. The domain
            ! charges the table once and checks every address-space mapping.
            request = publication_request(request%mandatory,sizes(2),sizes(3))
            call sample_memory(data,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant)
            if (.not. grant%job_ready) then
                sizes = 0
            end if
        end if
        if (sizes(1)>0) then
            call rows%install(builder,sizes,domain,ranks)
        end if
        call close_memory_domain(domain)
    end subroutine
end module isotope_direct_rows
