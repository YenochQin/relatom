! Assign unique labels within each symmetry block of the rounded LSJ report.
module jj2lsj_unique_labels
    use, intrinsic :: iso_fortran_env, only: real64, iostat_end, error_unit, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use input_error_handling, only: fail_input_io
    use jj2lsj_profile, only: profile_emit, profile_time
    implicit none (type, external)
    private
    public :: assign_unique_lsj_labels

    integer, parameter :: level_capacity = 10000, component_capacity = 10000
    integer, parameter :: label_length = 256
    character(*), parameter :: context = "assign_unique_lsj_labels: "

    type :: label_component
        real(real64) :: amplitude, weight
        character(label_length) :: label
    end type

    type :: level_header
        character(3) :: number
        character(5) :: j
        character(1) :: parity
        real(real64) :: energy, percentage
    end type

    type :: label_level
        type(level_header) :: header
        type(label_component), allocatable :: components(:)
        integer :: original_rank = 1
        logical :: assigned = .false.
    end type
contains
    subroutine assign_unique_lsj_labels(lsj_label_unit, unique_summary_unit, unique_label_unit)
        integer, intent(in) :: lsj_label_unit, unique_summary_unit, unique_label_unit
        character(53) :: report_header
        type(label_level), allocatable :: levels(:)
        integer :: status, count, longest
        logical :: last_block
        real(real64) :: phase_start

        rewind(lsj_label_unit,iostat=status)
        if (status /= 0) call fail_input_io(status,lsj_label_unit,context//"rewind labels")
        read(lsj_label_unit,"(A53)",iostat=status) report_header
        if (status /= 0) call fail_input_io(status,lsj_label_unit,context//"label header")
        if (len_trim(report_header) == 0) call fail_input_io(0,lsj_label_unit,context//"empty label header")
        write(unique_label_unit,"(A53)") report_header
        do
            phase_start = profile_time()
            call read_label_block(lsj_label_unit,levels,count,longest,last_block)
            call profile_emit("unique_read",phase_start,items=count)
            phase_start = profile_time()
            call assign_block(lsj_label_unit,unique_summary_unit,levels(:count),longest)
            call profile_emit("unique_assign_summary",phase_start,items=count)
            phase_start = profile_time()
            call write_label_block(unique_label_unit,levels(:count))
            if (.not.last_block) write(unique_label_unit,"(A)") " "
            call profile_emit("unique_write",phase_start,items=count)
            deallocate(levels)
            if (last_block) exit
        end do
    end subroutine assign_unique_lsj_labels

    subroutine read_label_block(unit, levels, count, longest, last_block)
        integer, intent(in) :: unit
        type(label_level), allocatable, intent(out) :: levels(:)
        integer, intent(out) :: count, longest
        logical, intent(out) :: last_block
        type(label_component), allocatable :: buffer(:), larger(:)
        type(label_level), allocatable :: directory(:)
        character(512) :: record
        integer :: status, n, i
        logical :: end_block

        allocate(levels(8),buffer(8),stat=status)
        if (status /= 0) call fail_input_io(0,unit,context//"cannot allocate label workspace")
        count = 0
        longest = 0
        last_block = .false.
        end_block = .false.
        do while (.not.end_block)
            if (count == level_capacity) then
                write(output_unit,"(A,I0)") "  level_capacity = ",level_capacity
                call fail_input_io(0,unit,context//"level capacity exceeded")
            end if
            if (count == size(levels)) then
                allocate(directory(min(2*count,level_capacity)),stat=status)
                if (status /= 0) call fail_input_io(0,unit,context//"cannot grow level directory")
                ! Assignment starts after the whole block is read. Move each completed payload once.
                do i = 1,count
                    directory(i)%header = levels(i)%header
                    call move_alloc(levels(i)%components,directory(i)%components)
                end do
                call move_alloc(directory,levels)
            end if
            count = count+1
            read(unit,"(A)",iostat=status) record
            if (status /= 0) call fail_input_io(status,unit,context//"level record")
            if (len_trim(record) < 50) call fail_input_io(0,unit,context//"short level record")
            associate (header => levels(count)%header)
                read(record,"(A3,A5,5X,A1,8X,F16.9,5X,F7.3)",iostat=status) &
                    header%number,header%j,header%parity,header%energy,header%percentage
                if (status /= 0) call fail_input_io(status,unit,context//"level fields")
                if (.not.ieee_is_finite(header%energy) .or. .not.ieee_is_finite(header%percentage)) &
                    call fail_input_io(0,unit,context//"nonfinite level fields")
            end associate

            n = 0
            do
                ! The legacy limit counts the lookahead record, including EOF.
                if (n == component_capacity) then
                    write(output_unit,"(A,I0)") "  component_capacity = ",component_capacity
                    call fail_input_io(0,unit,context//"component capacity exceeded")
                end if
                read(unit,"(A)",iostat=status) record
                if (status == iostat_end) then
                    last_block = .true.
                    end_block = .true.
                    exit
                end if
                if (status /= 0) call fail_input_io(status,unit,context//"component record")
                if (record(:7) /= "       ") then
                    backspace(unit,iostat=status)
                    if (status /= 0) call fail_input_io(status,unit,context//"next level backspace")
                    exit
                else if (len_trim(record) == 0) then
                    end_block = .true.
                    exit
                end if
                if (len_trim(record) < 37) call fail_input_io(0,unit,context//"short component record")
                if (n == size(buffer)) then
                    allocate(larger(min(2*n,component_capacity)),stat=status)
                    if (status /= 0) call fail_input_io(0,unit,context//"cannot grow component buffer")
                    larger(:n) = buffer
                    call move_alloc(larger,buffer)
                end if
                n = n+1
                associate (item => buffer(n))
                    read(record,"(7X,F12.8,3X,F11.8,3X,A)",iostat=status) item%amplitude,item%weight,item%label
                    if (status /= 0) call fail_input_io(status,unit,context//"component fields")
                    if (.not.ieee_is_finite(item%amplitude) .or. .not.ieee_is_finite(item%weight)) &
                        call fail_input_io(0,unit,context//"nonfinite component")
                    if (item%weight < 0.0_real64) call fail_input_io(0,unit,context//"negative component weight")
                end associate
            end do
            allocate(levels(count)%components(n),stat=status)
            if (status /= 0) call fail_input_io(0,unit,context//"cannot allocate level components")
            levels(count)%components(:) = buffer(:n)
            longest = max(longest,n)
        end do
        do i = 1,count
            if (size(levels(i)%components) == 0) call fail_input_io(0,unit,context//"level without components")
            if (levels(i)%components(1)%weight <= 0.0_real64) call fail_input_io(0,unit,context//"nonpositive leading weight")
        end do
    end subroutine read_label_block

    subroutine assign_block(unit, summary, levels, longest)
        integer, intent(in) :: unit, summary, longest
        type(label_level), intent(inout) :: levels(:)
        character(label_length), allocatable :: assigned_labels(:)
        type(label_component), allocatable :: scratch(:)
        integer :: status, assigned_count, chosen, candidate, i, n
        real(real64) :: largest_weight

        allocate(assigned_labels(size(levels)),scratch(longest),stat=status)
        if (status /= 0) call fail_input_io(0,unit,context//"cannot allocate label assignment workspace")
        write(summary,"(A)") "          Composition  Serial No.         Coupling"
        write(summary,"(A)") "                       of compos."
        write(summary,"(A5,A)") " J = ",trim(levels(size(levels))%header%j)
        write(summary,"(A)") "--------------------------------------------------"
        assigned_count = 0
        do while (assigned_count < size(levels))
            largest_weight = 0.0_real64
            chosen = 0
            do i = 1,size(levels)
                if (levels(i)%assigned) cycle
                if (levels(i)%components(1)%weight > largest_weight) then
                    chosen = i
                    largest_weight = levels(i)%components(1)%weight
                end if
            end do
            if (chosen == 0) call fail_input_io(0,unit,context//"no positive remaining component")
            associate (level => levels(chosen))
                n = size(level%components)
                candidate = 1
                i = 1
                do while (i <= assigned_count)
                    if (trim(assigned_labels(i)) == trim(level%components(candidate)%label)) then
                        candidate = candidate+1
                        if (candidate > n) call fail_input_io(0,unit,context//"no unused component label")
                        i = 1
                    else
                        i = i+1
                    end if
                end do
                level%original_rank = level%original_rank+candidate-1
                if (level%original_rank > n) then
                    write(error_unit,*) "The program is not able perform the identification for", " level = ",chosen
                    call fail_input_io(0,unit,context//"no unique identification")
                end if
                if (candidate > 1) then
                    ! A replacement must compete again with all remaining levels.
                    call rotate_left(level%components,candidate-1,scratch)
                    cycle
                end if
                assigned_count = assigned_count+1
                level%assigned = .true.
                assigned_labels(assigned_count) = level%components(1)%label
                write(summary,"(A,I4,2X,F12.9,I5,3X,A)") "Pos",chosen,largest_weight,level%original_rank, &
                    trim(assigned_labels(assigned_count))
                ! Keep the winner first and restore the original relative order of all other components.
                if (level%original_rank > 1) call rotate_left(level%components(2:),n-level%original_rank,scratch)
            end associate
        end do
        write(summary,"(A)") "--------------------------------------------------"
        write(summary,"(A)") ""
    end subroutine assign_block

    subroutine rotate_left(items, shift, scratch)
        type(label_component), intent(inout) :: items(:)
        integer, intent(in) :: shift
        type(label_component), intent(out) :: scratch(:)
        integer :: n

        if (shift == 0) return
        n = size(items)
        scratch(:n-shift) = items(shift+1:)
        scratch(n-shift+1:n) = items(:shift)
        items(:) = scratch(:n)
    end subroutine rotate_left

    subroutine write_label_block(unit, levels)
        integer, intent(in) :: unit
        type(label_level), intent(in) :: levels(:)
        integer :: i, j

        do i = 1,size(levels)
            associate (header => levels(i)%header)
                write(unit,"(A3,A5,5X,A1,8X,F16.9,5X,F7.3,A)") header%number,header%j,header%parity, &
                    header%energy,header%percentage,"%"
            end associate
            do j = 1,size(levels(i)%components)
                associate (item => levels(i)%components(j))
                    write(unit,"(7X,F12.8,3X,F11.8,3X,A)") item%amplitude,item%weight,trim(item%label)
                end associate
            end do
        end do
    end subroutine write_label_block
end module jj2lsj_unique_labels
