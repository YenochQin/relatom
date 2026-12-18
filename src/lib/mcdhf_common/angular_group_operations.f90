! Rank-local CSF--ANG traversal. Neither operation performs a reduction.
module angular_group_operations
    use iso_fortran_env, only: int64, real64
    use angular_reader, only: decode_mcp_label
    use angular_solver_input, only: angular_input, angular_group
    use input_error_handling, only: fail_file_io
    use one_electron_radial_integral, only: integrate_one_electron_radial
    use slater_radial_integral, only: calculate_slater_radial_integral
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    implicit none (type, external)
    private
    public :: group_window, channel_scan, channel_report, wall_clock, add_angular_matrix, contract_channel

    type :: channel_scan
        integer :: block, channel
        integer(int64) :: group_index = 0, consumed = 0
        type(angular_group) :: group
        integer(int64) :: groups_read = 0, groups_skipped = 0, contributions = 0, skipped_contributions = 0
        integer(int64) :: bytes_read = 0, bytes_skipped = 0, directory_bytes = 0, sparse_bytes = 0
        integer(int64) :: payload_reads = 0, largest_group_contribution_count = 0
        real(real64) :: directory_seconds = 0, decode_seconds = 0, payload_seconds = 0
        real(real64) :: accumulate_seconds = 0, radial_seconds = 0, skip_seconds = 0
    end type

    ! A group may span several physical segments and several caller windows.
    type :: group_window
        integer, allocatable :: positions(:), columns(:)
        real(real64), allocatable :: values(:)
        integer :: count
        logical :: last
    end type

    abstract interface
        function wall_clock() result(seconds)
            import real64
            real(real64) :: seconds
        end function
        subroutine channel_report(source,orbital,cursor)
            import channel_scan
            character(*), intent(in) :: source
            integer, intent(in) :: orbital
            type(channel_scan), intent(in) :: cursor
        end subroutine
    end interface
contains
    subroutine start_channel(scan,block,channel,clock)
        type(channel_scan), intent(out) :: scan
        integer, intent(in) :: block,channel
        procedure(wall_clock) :: clock
        real(real64) :: started

        scan%block = block
        scan%channel = channel
        started = clock()
        if (angular_input%block /= block) then
            call angular_input%select_block(block)
            scan%sparse_bytes = angular_input%current%directory_offset-angular_input%current%sparse_offset
        end if
        scan%directory_bytes = angular_input%unreported_directory_bytes
        angular_input%unreported_directory_bytes = 0
        scan%bytes_read = scan%directory_bytes
        scan%directory_seconds = clock()-started
    end subroutine

    logical function next_group(scan,orbitals,clock) result(found)
        type(channel_scan), intent(inout) :: scan
        integer, intent(out) :: orbitals(4)
        procedure(wall_clock) :: clock
        real(real64) :: started

        if (scan%consumed /= scan%group%count) call fail_file_io("Advance group",0,"Incomplete angular group",scan%block)
        found = angular_input%get_group(scan%channel,scan%group_index,scan%group)
        if (.not. found) return
        scan%consumed = 0
        scan%largest_group_contribution_count = max(scan%largest_group_contribution_count,scan%group%count)
        started = clock()
        call decode_mcp_label(scan%group%label,scan%channel==31,orbitals)
        scan%decode_seconds = scan%decode_seconds+(clock()-started)
    end function

    subroutine next_window(scan,window,clock)
        type(channel_scan), intent(inout) :: scan
        type(group_window), intent(inout) :: window
        procedure(wall_clock) :: clock
        integer(int64) :: offset,capacity,reads,bytes
        integer :: n
        real(real64) :: started

        offset = scan%group%offset+scan%consumed
        capacity = angular_input%file%header%segment_capacity
        n = int(min(scan%group%count-scan%consumed,capacity-mod(offset,capacity),size(window%values,kind=int64)))
        if (n <= 0) call fail_file_io("Angular window",0,"Empty group intersection",scan%block)
        started = clock()
        reads = angular_input%reads
        bytes = angular_input%payload_bytes
        if (allocated(window%columns)) then
            call angular_input%read_values(offset,window%positions(:n),window%values(:n),window%columns(:n))
        else
            call angular_input%read_values(offset,window%positions(:n),window%values(:n))
        end if
        scan%payload_seconds = scan%payload_seconds+(clock()-started)
        scan%payload_reads = scan%payload_reads+(angular_input%reads-reads)
        scan%bytes_read = scan%bytes_read+(angular_input%payload_bytes-bytes)
        if (scan%consumed == 0) scan%groups_read = scan%groups_read+1
        scan%contributions = scan%contributions+n
        scan%consumed = scan%consumed+n
        window%count = n
        window%last = scan%consumed == scan%group%count
    end subroutine

    subroutine add_angular_matrix(block,values,read_capacity,clock,report)
        integer, intent(in) :: block,read_capacity
        real(real64), intent(inout) :: values(:)
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        type(channel_scan) :: scan
        type(group_window) :: window
        integer :: channel,orbitals(4),i,position,status,n
        real(real64) :: radial,started

        if (angular_input%block /= block .or. size(values,kind=int64) /= angular_input%current%sparse_positions) &
            call fail_file_io("Angular matrix",0,"Wrong block or matrix extent",block)
        n = min(read_capacity,angular_input%file%header%segment_capacity)
        allocate(window%positions(n),window%values(n),stat=status)
        if (status /= 0) call fail_file_io("Angular matrix",status,"Cannot allocate window",block)
        do channel = 31,32+angular_input%file%header%max_multipole_rank
            call start_channel(scan,block,channel,clock)
            do while (next_group(scan,orbitals,clock))
                started = clock()
                if (channel == 31) then
                    radial = integrate_one_electron_radial(orbitals(1),orbitals(2),0)
                else
                    radial = calculate_slater_radial_integral(orbitals(1),orbitals(2),orbitals(3),orbitals(4),channel-32)
                end if
                scan%radial_seconds = scan%radial_seconds+(clock()-started)
                do
                    call next_window(scan,window,clock)
                    started = clock()
                    do i = 1,window%count
                        position = window%positions(i)
                        values(position) = values(position)+radial*window%values(i)
                    end do
                    scan%accumulate_seconds = scan%accumulate_seconds+(clock()-started)
                    if (window%last) exit
                end do
            end do
            call report("matrix",0,scan)
        end do
    end subroutine

    subroutine contract_channel(block,channel,eol,required,labels,values,stored,window,clock,report)
        integer, intent(in) :: block,channel
        logical, intent(in) :: eol,required(:)
        integer, intent(inout) :: labels(:)
        real(real64), intent(inout) :: values(:)
        integer(int64), intent(inout) :: stored
        type(group_window), intent(inout) :: window
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        type(channel_scan) :: scan
        integer :: orbitals(4),i,row,column,block_index
        real(real64) :: term,total,started

        block_index = block
        call start_channel(scan,block,channel,clock)
        do while (next_group(scan,orbitals,clock))
            if (.not. any(required(orbitals))) then
                started = clock()
                scan%groups_skipped = scan%groups_skipped+1
                scan%skipped_contributions = scan%skipped_contributions+scan%group%count
                scan%bytes_skipped = scan%bytes_skipped+12*scan%group%count
                scan%consumed = scan%group%count
                scan%skip_seconds = scan%skip_seconds+(clock()-started)
                cycle
            end if
            total = 0.0_real64
            do
                call next_window(scan,window,clock)
                started = clock()
                do i = 1,window%count
                    row = angular_input%current%row_indices(window%positions(i))
                    column = window%columns(i)
                    term = csf_density_matrix_element(eol,row,column,block_index)*window%values(i)
                    if (row /= column) term = term+term
                    total = total+term
                end do
                scan%accumulate_seconds = scan%accumulate_seconds+(clock()-started)
                if (window%last) exit
            end do
            stored = stored+1
            labels(stored) = scan%group%label
            values(stored) = total
        end do
        call report("contraction",0,scan)
    end subroutine
end module angular_group_operations
