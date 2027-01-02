! Exercise recoverable errors before a collective checkpoint terminates the job.
module transition_budget_fixture
    use iso_fortran_env, only: int64
    implicit none (type, external)
    logical :: called = .false.
    integer(int64) :: room, required, requested
    integer :: grants = 0
contains
    subroutine generation_grant(stage,code,mandatory,demand,granted)
        character(*), intent(in) :: stage
        integer, intent(in) :: code
        integer(int64), intent(in) :: mandatory,demand
        integer(int64), intent(out) :: granted

        if (stage /= "transition-generation" .or. code /= 0) error stop "Generation must use a joint grant"
        grants = grants+1
        required = mandatory
        requested = demand
        granted = min(room,demand)
    end subroutine

    subroutine grant(stage,code,mandatory,demand,granted)
        character(*), intent(in) :: stage
        integer, intent(in) :: code
        integer(int64), intent(in) :: mandatory,demand
        integer(int64), intent(out) :: granted

        if (stage /= "transition-contraction" .or. code /= 1 .or. mandatory <= 0 .or. demand /= 0) &
            error stop "Unexpected transition grant"
        called = .true.
        granted = demand
    end subroutine
end module transition_budget_fixture

program transition_boundaries
    use iso_fortran_env, only: int64, real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use binary_stream_writer, only: stream_writer, require_stream
    use transition_pair_staging, only: pair_buffer
    use transition_angular_cache, only: seal_cache
    use input_error_handling, only: discard_staging
    use transition_basis_blocks, only: block_directory, multipole_run
    use transition_coordination, only: plan_contraction
    use transition_matrix_workspace, only: transition_coefficient_capacity
    use transition_budget_fixture, only: grant, called, generation_grant, room, required, requested, grants
    implicit none (type, external)
    character(16) :: mode

    call get_command_argument(1,mode)
    select case (mode)
    case ("capacity","zero")
        call check_capacity()
        call check_generation_budget()
    case ("staging")
        call check_staging()
        call check_mixed_sizes()
    case ("seal")
        call check_seal(.true.,.false.)
        call check_seal(.false.,.false.)
        call check_seal(.true.,.true.)
    case default
        error stop "Unknown test"
    end select
contains
    subroutine check_capacity()
        type(block_directory) :: blocks
        type(multipole_run) :: run
        allocate(blocks%initial(1),blocks%final(1),run%angular(1,1))
        blocks%initial%csfs = 1
        blocks%initial%levels = 1
        blocks%final = blocks%initial
        run%angular%terms = 1
        transition_coefficient_capacity = merge(0,1,mode == "zero")
        call plan_contraction(1,blocks,run,grant)
        if (.not.called .or. mode == "zero") error stop "Invalid grant callback"
    end subroutine

    subroutine check_generation_budget()
        use transition_coordination, only: plan_generation
        use memory_budget, only: mib
        use orbital_csf_basis, only: orbital_count
        type(block_directory) :: blocks
        type(multipole_run) :: runs(3)
        integer :: slots,k
        integer(int64) :: scatter,one

        orbital_count = 2
        allocate(blocks%initial(1),blocks%final(1))
        blocks%initial%csfs = 1
        blocks%final%csfs = 3
        do k = 1,3
            allocate(runs(k)%allowed(1,1),source=.true.)
        end do
        room = 96+24
        call plan_generation(blocks,runs,[1],2,0,generation_grant,slots,scatter)
        if (slots /= 1 .or. scatter /= 96) error stop "Single scatter reserve"
        one = required
        call plan_generation(blocks,runs,[1,3],2,0,generation_grant,slots,scatter)
        if (required <= one+mib .or. requested /= 96+24*8192) error stop "Missing writer and histogram costs"
        if (slots /= 1 .or. scatter /= 96) error stop "Tail charged per operator"
        room = 95
        call plan_generation(blocks,runs,[1,3],2,0,generation_grant,slots,scatter)
        if (slots /= 0 .or. scatter /= 95) error stop "Must spill before refusing scatter"
        call plan_generation(blocks,runs,[1,3],2,1,generation_grant,slots,scatter)
        if (required /= 2*mib .or. requested /= 0) error stop "Empty rank needs only writers"
        call plan_generation(blocks,runs,[integer ::],2,0,generation_grant,slots,scatter)
        if (required /= 0 .or. requested /= 0 .or. grants /= 5) error stop "Hit rank must join zero grant"
    end subroutine

    subroutine check_staging()
        type(pair_buffer) :: buffer
        type(stream_writer) :: scratch, output
        integer :: code
        character(:), allocatable :: message

        call buffer%initialize(0,output)
        call buffer%append_pair(scratch,1_int64,1,1,[1],[ieee_value(0.0_real64,ieee_quiet_nan)])
        code = scratch%error%code
        if (code == 0 .or. scratch%handle() /= -1) error stop "Direct spill must fail"
        message = scratch%error%message
        call buffer%append_pair(scratch,2_int64,2,1,[1],[1.0_real64])
        if (scratch%error%code /= code .or. scratch%handle() /= -1) error stop "Lost first spill error"
        if (scratch%error%message /= message) error stop "Lost first spill message"
        ! A failed direct write must not advance the disk prefix.
        call buffer%start_replay(-1,0_int64,output)
        call buffer%finish_replay(-1,output)
    end subroutine

    subroutine check_mixed_sizes()
        type(pair_buffer) :: buffer
        type(stream_writer) :: scratch, output
        integer, parameter :: lengths(3) = [1,3,1], keys(3) = [11,22,33]
        integer :: i,unit,bra,ket,n,labels(3)
        real(real64) :: terms(3),actual(3)
        integer(int64) :: bytes

        call buffer%initialize(1,output)
        do i = 1,3
            n = lengths(i)
            terms = real(keys*i,real64)
            call buffer%append_pair(scratch,int(i,int64),i,1,keys(:n),terms(:n))
            call require_stream(scratch)
        end do
        call scratch%release_unit(unit)
        call require_stream(scratch)
        inquire(unit=unit,size=bytes)
        if (bytes /= 72) error stop "Wrong spill prefix"
        call buffer%start_replay(unit,96_int64,output)
        do i = 1,3
            call buffer%read_pair(unit,output,int(i,int64),bra,ket,n,labels,actual)
            if (bra /= i .or. ket /= 1 .or. n /= lengths(i)) error stop "Mixed pair order"
            if (any(labels(:n) /= keys(:n))) error stop "Mixed pair labels"
            terms = real(keys*i,real64)
            if (any(transfer(actual(:n),[0_int64]) /= transfer(terms(:n),[0_int64]))) error stop "Mixed pair terms"
        end do
        call buffer%finish_replay(unit,output)
        close(unit)
    end subroutine

    subroutine check_seal(persistent,valid)
        logical, intent(in) :: persistent,valid
        type(stream_writer) :: output
        integer :: unit, other
        logical :: exists,connected
        character(:), allocatable :: staging

        open(newunit=other,status="scratch")
        if (persistent) then
            call output%open_staged("transition-boundary.cache")
        else
            call output%open_scratch()
        end if
        call output%append("expected")
        call require_stream(output)
        staging = output%staging_path()
        call seal_cache(output,unit,merge("expected","mismatch",valid))
        if (valid) then
            call require_stream(output)
            inquire(file=staging,opened=connected)
            if (.not.connected) error stop "Lost staged reader"
        else
            if (output%error%code == 0) error stop "Wrong envelope accepted"
            if (unit /= -1) error stop "Failed seal retained a reader"
            if (output%error%operation /= "Reopen transition cache") error stop "Lost envelope error"
        end if
        call discard_staging()
        if (persistent) then
            inquire(file=staging,exist=exists)
            if (exists) error stop "Staging file survived cleanup"
        end if
        inquire(unit=other,opened=connected)
        if (.not.connected) error stop "Closed unrelated file"
        close(other)
    end subroutine
end program transition_boundaries
