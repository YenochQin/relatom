module isotope_fixed_groups
    use isotope_group_storage
    use iso_fortran_env, only: int64,error_unit
    use memory_settings, only: observed_room,memory_report_mode
    implicit none (type, external)
    private :: int64, error_unit, observed_room, memory_report_mode
    type, public :: isotope_timer
        integer :: rank=0
        integer(int64) :: started=0,rate=0
    contains
        procedure :: start
        procedure :: mark
    end type
contains
    subroutine report_group_layout(rank,ranks,root_only,elements,slots)
        integer, intent(in) :: rank,ranks,elements,slots
        logical, intent(in) :: root_only
        integer :: local
        if (memory_report_mode() /= 2) return
        local = groups_on_rank(rank,ranks)
        if (root_only) local = merge(group_count,0,rank==0)
        write(error_unit,'(*(g0))') "isotope groups rank=",rank," ranks=",ranks," root_only=",root_only, &
            " slots=",slots," local_groups=",local," allocated_B=",group_bytes(elements,slots), &
            " local_B=",group_bytes(elements,local)
    end subroutine

    subroutine start(self,rank,one_hit,sms_hit,root_only)
        class(isotope_timer), intent(out) :: self
        integer, intent(in) :: rank
        logical, intent(in) :: one_hit,sms_hit,root_only
        if (memory_report_mode() /= 2) return
        self%rank = rank
        write(error_unit,'(*(g0))') "isotope path rank=",rank," one_hit=",one_hit," sms_hit=",sms_hit, &
            " root_only=",root_only
        call system_clock(self%started,self%rate)
    end subroutine

    subroutine mark(self,phase)
        class(isotope_timer), intent(inout) :: self
        character(*), intent(in) :: phase
        integer(int64) :: now,maximum,elapsed
        if (self%rate <= 0) return
        call system_clock(now,count_max=maximum)
        elapsed = now-self%started
        if (now < self%started) elapsed = maximum-self%started+1+now
        write(error_unit,'(*(g0))') "isotope interval rank=",self%rank," phase=",phase, &
            " ticks=",elapsed," ticks_per_s=",self%rate
        call system_clock(self%started)
    end subroutine

    subroutine start_serial_groups(levels,points)
        integer, intent(in) :: levels,points
        integer :: status,elements
        integer(int64) :: room

        elements = group_elements(levels,points)
        if (elements == 0) error stop "Isotope group size exceeds count capacity"
        room = observed_room(operation='isotope-groups',block=0,mandatory=group_bytes(elements,group_count))
        if (room >= 0 .and. room < group_bytes(elements,group_count)) &
            error stop "Insufficient memory for 384 isotope groups"
        call allocate_groups(levels,points,0,1,status)
        if (status /= 0) error stop "Cannot allocate 384 isotope groups"
        call report_group_layout(0,1,.false.,elements,group_count)
    end subroutine
end module isotope_fixed_groups
