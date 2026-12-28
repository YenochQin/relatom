! Groups, not ranks, define the floating-point summation order. Each local
! slot holds all levels of nine scalars, followed by the density samples.
module isotope_fixed_groups
    use iso_fortran_env, only: int64, real64,error_unit
    use isotope_shift_options
    use memory_settings, only: observed_room,memory_report_mode
    implicit none (type, external)
    private
    public :: group_count, groups_on_rank, group_offset, group_elements, group_values, level_density_profiles
    public :: start_serial_groups, allocate_groups, next_column, select_cached_column, merge_groups, release_groups

    public :: slot_count,group_bytes,report_group_layout
    type, public :: isotope_timer
        integer :: rank=0
        integer(int64) :: started=0,rate=0
    contains
        procedure :: start
        procedure :: mark
    end type
    integer, parameter :: group_count = 384, scalar_count = 9
    real(real64), allocatable, target :: group_values(:,:,:)
    real(real64), pointer :: level_density_profiles(:,:) => null()
    integer :: owner, processes, current_slot
contains
    pure integer function groups_on_rank(rank, ranks) result(count)
        integer, intent(in) :: rank, ranks
        count = group_count/ranks + merge(1,0,rank < mod(group_count,ranks))
    end function

    ! Number of groups preceding this rank in the packed receive buffer.
    pure integer function group_offset(rank, ranks) result(offset)
        integer, intent(in) :: rank, ranks
        offset = rank*(group_count/ranks) + min(rank,mod(group_count,ranks))
    end function

    pure integer function group_elements(levels, points) result(count)
        integer, intent(in) :: levels, points
        integer(int64) :: elements
        count = 0
        if (levels < 1 .or. points < 0) return
        elements = int(levels,int64)*(scalar_count+int(points,int64))
        if (huge(0)/elements >= group_count) count = int(elements)
    end function

    pure integer function slot_count(rank,ranks,root_only) result(slots)
        integer, intent(in) :: rank,ranks
        logical, intent(in) :: root_only
        slots = 0
        if (rank == 0) then
            slots = group_count
        else if (.not. root_only) then
            slots = groups_on_rank(rank,ranks)
        end if
    end function

    pure integer(int64) function group_bytes(elements,slots) result(bytes)
        integer, intent(in) :: elements,slots
        bytes = int(elements,int64)*slots*(storage_size(0.0_real64)/8)
    end function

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

    subroutine allocate_groups(levels,points,rank,ranks,status)
        integer, intent(in) :: levels,points,rank,ranks
        integer, intent(out) :: status
        integer :: slots

        owner = rank
        processes = ranks
        current_slot = 0
        ! Rank zero gathers in place. Its local groups occupy the first slots.
        slots = slot_count(rank,ranks,.false.)
        allocate(group_values(levels,scalar_count+points,slots),stat=status)
        if (status /= 0) return
        group_values = 0.0_real64
        if (slots > 0) call bind_slot(1)
    end subroutine

    subroutine bind_slot(slot)
        integer, intent(in) :: slot

        if (slot == current_slot) return
        current_slot = slot
        leading_sms_by_level => group_values(:,1,slot)
        total_sms_by_level => group_values(:,2,slot)
        contact_density_by_level => group_values(:,3,slot)
        total_nms_by_level => group_values(:,4,slot)
        radius_by_level => group_values(:,5,slot)
        radius_squared_by_level => group_values(:,6,slot)
        inverse_radius_by_level => group_values(:,7,slot)
        inverse_radius_squared_by_level => group_values(:,8,slot)
        leading_nms_by_level => group_values(:,9,slot)
        level_density_profiles => group_values(:,scalar_count+1:,slot)
    end subroutine

    ! Start each operator with column = 0. At a cycle boundary restart from
    ! this rank's first group even when the rank count does not divide 384.
    logical function next_column(column, count) result(found)
        integer, intent(inout) :: column
        integer, intent(in) :: count
        integer :: group, stride

        found = .false.
        if (owner >= group_count) return
        if (column == 0) then
            stride = owner+1
        else
            group = mod(column-1,group_count)
            stride = processes
            if (stride >= group_count-group) stride = group_count-group+owner
        end if
        if (stride > count-column) return
        column = column+stride
        call bind_slot(1+mod(column-1,group_count)/processes)
        found = .true.
    end function

    logical function select_cached_column(column) result(owned)
        integer, intent(in) :: column
        integer :: group

        group = mod(column-1,group_count)
        owned = mod(group,processes) == owner
        if (owned) call bind_slot(1+group/processes)
    end function

    subroutine merge_groups()
        integer :: group,rank,slot(group_count),stride,left,right

        ! Gatherv stores groups in rank order. Map tree leaves back to global
        ! group numbers without copying the receive buffer.
        do group = 0,group_count-1
            rank = mod(group,processes)
            slot(group+1) = group_offset(rank,processes) + group/processes + 1
        end do
        stride = 1
        do while (stride < group_count)
            do group = 1,group_count-stride,2*stride
                left = slot(group)
                right = slot(group+stride)
                group_values(:,:,left) = group_values(:,:,left) + group_values(:,:,right)
            end do
            stride = 2*stride
        end do
        call bind_slot(1)
    end subroutine

    subroutine release_groups()
        nullify(leading_sms_by_level,total_sms_by_level,contact_density_by_level,total_nms_by_level, &
            radius_by_level,radius_squared_by_level,inverse_radius_by_level,inverse_radius_squared_by_level, &
            leading_nms_by_level,level_density_profiles)
        if (allocated(group_values)) deallocate(group_values)
    end subroutine
end module isotope_fixed_groups
