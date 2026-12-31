! Alternate complete hits, partial hits and full rebuilds. Hit ranks go
! straight to the result reduction while other ranks sort their own groups.
program biorthogonal_budget_mpi_test
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use mpi_f08
    use mpi_state, only: mpi_rank,mpi_process_count
    use iso_fortran_env, only: int64,real64
    use biorthogonal_budget, only: transfer_budget
    use biorthogonal_budget_mpi, only: plan_transfers
    use biorthogonal_staging, only: begin_staging,append_transfer
    use transfer_storage, only: staging_bytes,scratch_live
    use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
    use binary_stream_writer, only: stream_writer,require_stream
    implicit none (type,external)
    character(1024) :: prefix
    type(transfer_budget) :: plan,limited
    type(stream_writer) :: sink
    logical :: hit
    integer :: state,step,rank_count,unit,i
    integer(int64) :: total,positions(2),expected
    integer(int64), parameter :: grant = 524288

    call install_config("biorthtransform","batch_size"//nul//"1"//nul//"budget"//nul//"coordinated"//nul)
    call get_command_argument(1,prefix)
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,mpi_rank)
    call mpi_comm_size(mpi_comm_world,mpi_process_count)
    do step = 1,4
        state = 1+mod(step-1,2)
        select case(step)
        case(1)
            hit = .true.
            rank_count = 0
        case(2)
            hit = mpi_rank /= 0
            rank_count = 1
        case(3)
            hit = .false.
            rank_count = mpi_process_count
        case default
            hit = mod(mpi_rank,2)==0
            rank_count = mpi_process_count/2
        end select
        call plan_transfers(plan,state,hit,trim(prefix))
        if (.not. plan%coordinated .or. plan%rebuilders /= rank_count) error stop "rebuilders"
        if (hit) then
            if (plan%grant /= 0) error stop "cache hit charged"
        else
            limited = plan
            limited%grant = 0
            call limited%begin_block(trim(prefix))
            if (limited%limit /= 0) error stop "known zero grant expanded"
            limited%grant = -1
            call limited%begin_block(trim(prefix))
            if (limited%limit /= 0) error stop "unknown grant expanded"
            call plan%begin_block(trim(prefix))
            if (plan%limit /= grant/rank_count) error stop "double grant or repeated division"
            open(newunit=unit,status="scratch",access="stream",form="unformatted")
            call sink%attach(unit)
            call begin_staging(2,plan%limit)
            do i=1,mpi_rank+2
                call append_transfer(2,i,1,217,real(i,real64))
            end do
            call sort_biorthogonal_mcp([0_int64,mpi_rank+2_int64],1,sink,positions,plan)
            call sink%release_unit()
            call require_stream(sink)
            close(unit)
            if (scratch_live /= 0 .or. staging_bytes /= 0) error stop "leaked storage"
        end if
        call mpi_allreduce(plan%grant,total,1,mpi_integer8,mpi_sum,mpi_comm_world)
        expected = merge(grant,0_int64,rank_count > 0)
        if (total /= expected) error stop "node grant"
    end do
    call mpi_finalize()
end program
