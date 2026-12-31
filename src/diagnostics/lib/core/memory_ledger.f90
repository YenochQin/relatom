! One process per rank. Only the rank's control thread reports lifecycle events.
! No business storage, sampling, MPI access or changes to grants.
module memory_ledger
    use iso_fortran_env, only: int64, error_unit
    use memory_budget, only: checked_add, unknown
    use memory_snapshot, only: observation
    use memory_settings, only: memory_report_mode
    implicit none (type, external)
    private
    integer(int64) :: sequence = 0
    integer :: report_mode = -1

    ! Keep the token with its owner. Scope exit releases local scratch. Transfer
    ! tokens alongside move_alloc, never copy a live token into another owner.
    type, public :: memory_object
        private
        character(32) :: name = ''
        character(8) :: scope = 'private'
        integer :: rank = 0, owner = 0, block = 0
        integer(int64) :: replaces = 0
        integer(int64) :: generation = 0, capacity = 0, used = 0, pending = 0, promised = 0
        logical :: live = .false.
    contains
        procedure :: request
        procedure :: extend
        procedure :: acquire
        procedure :: touch
        procedure :: observe_prefix
        procedure :: reusable
        procedure :: release
        procedure :: move_to
        procedure :: transfer
        procedure, private :: emit
        final :: finish
    end type
contains
    subroutine emit(self,operation)
        class(memory_object), intent(in) :: self
        character(*), intent(in) :: operation
        integer(int64) :: ticks

        call system_clock(ticks)
        sequence = sequence+1
        write(error_unit,'(*(g0))') 'memory stage=allocation rank=',self%rank,' seq=',sequence,' ticks=',ticks, &
            ' generation=',self%generation,' replaces=',self%replaces,' object=',trim(self%name),' operation=',operation, &
            ' block=',self%block,' scope=',trim(self%scope),' owner=',self%owner,' capacity_B=',self%capacity, &
            ' used_B=',trim(observation(self%used)),' pending_B=',self%pending
    end subroutine

    ! The requested upper bound is separate from bytes promised a future write.
    subroutine request(self,name,rank,block,bytes,local_rank,replacing)
        class(memory_object), intent(inout) :: self
        character(*), intent(in) :: name
        integer, intent(in) :: rank,block
        integer(int64), intent(in) :: bytes
        integer, optional, intent(in) :: local_rank
        type(memory_object), optional, intent(in) :: replacing

        if (report_mode < 0) report_mode = memory_report_mode()
        if (report_mode /= 2) return
        self%replaces = 0
        if (present(replacing)) self%replaces = replacing%generation
        self%generation = sequence+1
        self%rank = rank
        self%block = block
        self%name = name
        self%owner = rank
        self%scope = 'private'
        if (present(local_rank)) then
            ! Shared windows are owned by local rank zero in their domain.
            self%owner = 0
            self%scope = merge('shared ','mapping',local_rank==0)
        end if
        self%capacity = bytes
        self%used = unknown
        self%pending = 0
        self%promised = 0
        self%live = .false.
        call self%emit('request')
    end subroutine

    ! Serial preloading retains all prior windows until the dataset closes.
    ! One aggregate token per block avoids allocating metadata per window.
    subroutine extend(self,bytes,status)
        class(memory_object), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        integer, optional, intent(in) :: status
        if (.not.self%live) return
        if (.not.present(status)) then
            self%pending = bytes
            call self%emit('extend')
        else if (status/=0) then
            self%pending = 0
            call self%emit('cancel')
        else
            self%capacity = checked_add(self%capacity,bytes)
            self%promised = self%capacity
            call self%emit('retain')
        end if
    end subroutine

    subroutine acquire(self,status,actual,promised)
        class(memory_object), intent(inout) :: self
        integer, intent(in) :: status
        integer(int64), optional, intent(in) :: actual,promised
        if (self%generation == 0) return
        if (status /= 0) then
            call self%release()
            return
        end if
        self%live = .true.
        if (present(actual)) self%capacity = actual
        if (present(promised)) self%pending = promised
        self%promised = self%pending
        call self%emit('acquire')
    end subroutine

    ! Observe a populated prefix at a batch boundary. Reusing or emptying
    ! that prefix does not renew the original first-write commitment.
    subroutine touch(self,used)
        class(memory_object), intent(inout) :: self
        integer(int64), optional, intent(in) :: used
        if (.not.self%live) return
        self%used = self%capacity
        if (present(used)) self%used = used
        self%pending = min(self%pending,max(0_int64,self%promised-self%used))
        call self%emit('touch')
    end subroutine

    ! Batch scratch can be initialized progressively. Observe only growth.
    subroutine observe_prefix(self,bytes)
        class(memory_object), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        if (self%live .and. bytes>self%used) call self%touch(bytes)
    end subroutine

    ! Only a caller which retains storage for the next batch may claim reuse.
    subroutine reusable(self)
        class(memory_object), intent(inout) :: self
        if (.not.self%live) return
        self%used = 0
        call self%emit('reuse')
    end subroutine

    subroutine transfer(self)
        class(memory_object), intent(in) :: self
        if (self%live) call self%emit('move')
    end subroutine

    subroutine move_to(self,destination)
        class(memory_object), intent(inout) :: self
        type(memory_object), intent(inout) :: destination
        if (.not.self%live) return
        call destination%release()
        destination = self
        self%generation = 0
        self%live = .false.
        call destination%transfer()
    end subroutine

    subroutine release(self)
        class(memory_object), intent(inout) :: self
        if (self%generation == 0) return
        if (self%live) then
            call self%emit('release')
        else
            call self%emit('rollback')
        end if
        self%generation = 0
        self%live = .false.
    end subroutine

    subroutine finish(self)
        type(memory_object), intent(inout) :: self
        call self%release()
    end subroutine
end module memory_ledger
