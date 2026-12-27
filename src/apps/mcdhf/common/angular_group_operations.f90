! Rank-local ANG-CSFS traversal. Neither operation performs a reduction.
module angular_group_operations
    use iso_fortran_env, only: int64, real64
    use angular_reader, only: decode_mcp_label
    use angular_solver_input, only: angular_input, angular_group
    use angular_window_operations, only: window_result,evaluate_windows,wall_clock
    use angular_window_storage, only: structure_bytes
    use input_error_handling, only: fail_file_io
    use one_electron_radial_integral, only: integrate_one_electron_radial
    use slater_radial_integral, only: calculate_slater_radial_integral
    use sparse_density, only: block_density, report_fallback
    use contraction_budget, only: policy, density_policy, map_bytes
    use memory_settings, only: report_policy
    use angular_reader, only: column_map_limit
    implicit none (type, external)
    private
    public :: group_window, channel_scan, channel_report, wall_clock, add_angular_matrix, contract_channel

    public :: start_channel, next_group, contract_group, skip_group
    public :: scan_window_block,window_result

    type :: channel_scan
        character(8) :: density_mode = ""
        integer(int64) :: evaluations = 0, hits = 0, density_bytes = 0
        real(real64) :: precompute_seconds = 0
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
        subroutine channel_report(source,orbital,cursor)
            import channel_scan
            implicit none (type, external)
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
            scan%sparse_bytes = structure_bytes(angular_input%file%header,angular_input%current)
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

    ! One block scan covers multiple channels. Charge shared segments once.
    subroutine scan_window_block(block,orbital,result,clock,report,batch,matrix,eol,required,only_channel,flips,absolute)
        integer, intent(in) :: block,orbital,batch
        type(window_result), intent(out) :: result
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        real(real64), optional, intent(inout) :: matrix(:)
        logical, optional, intent(in) :: eol,required(:),absolute
        integer, optional, intent(in) :: only_channel,flips(2)
        type(channel_scan) :: scan
        integer(int64) :: bytes,reads,directory
        real(real64) :: started

        call start_channel(scan,block,0,clock)
        if (present(only_channel)) scan%channel=only_channel
        bytes=angular_input%payload_bytes
        reads=angular_input%reads
        directory=angular_input%directory_bytes
        started=clock()
        call evaluate_windows(block,result,clock,batch,matrix,eol,required,only_channel,flips,absolute)
        scan%accumulate_seconds=max(0.0_real64,clock()-started-result%radial_time-result%density_time &
            -result%payload_time-result%directory_time)
        scan%directory_seconds=scan%directory_seconds+result%directory_time
        scan%largest_group_contribution_count=result%largest
        scan%bytes_skipped=result%skipped_bytes
        scan%payload_reads=angular_input%reads-reads
        scan%directory_bytes=scan%directory_bytes+(angular_input%directory_bytes-directory)
        scan%bytes_read=scan%directory_bytes+(angular_input%payload_bytes-bytes)
        scan%payload_seconds=result%payload_time
        scan%groups_read=count(result%selected,kind=int64)
        scan%groups_skipped=angular_input%current%group_count-scan%groups_read
        scan%contributions=result%contributions
        scan%skipped_contributions=angular_input%current%contribution_count-result%contributions
        if (present(matrix)) then
            scan%radial_seconds=result%radial_time
            call report("matrix",orbital,scan)
        else
            scan%density_mode=merge("direct","window",density_policy=="direct")
            scan%precompute_seconds=result%density_time
            scan%density_bytes=result%density_bytes
            if (density_policy/="direct") scan%hits=result%contributions
            scan%evaluations=result%evaluations
            call report("contraction",orbital,scan)
        end if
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
        if (angular_input%file%header%order_kind/=1) then
            block
                type(window_result) :: radial_table
                call scan_window_block(block,0,radial_table,clock,report,read_capacity,matrix=values)
            end block
            return
        end if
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

    subroutine skip_group(scan,clock)
        type(channel_scan), intent(inout) :: scan
        procedure(wall_clock) :: clock
        real(real64) :: started

        started = clock()
        scan%groups_skipped = scan%groups_skipped+1
        scan%skipped_contributions = scan%skipped_contributions+scan%group%count
        scan%bytes_skipped = scan%bytes_skipped+12*scan%group%count
        scan%consumed = scan%group%count
        scan%skip_seconds = scan%skip_seconds+(clock()-started)
    end subroutine

    subroutine contract_group(scan,window,density,clock,total,absolute_sum)
        real(real64), optional, intent(out) :: absolute_sum
        type(channel_scan), intent(inout) :: scan
        type(group_window), intent(inout) :: window
        type(block_density), intent(inout) :: density
        procedure(wall_clock) :: clock
        real(real64), intent(out) :: total
        integer :: i
        logical :: diagonal
        real(real64) :: element,term,started
        integer(int64) :: evaluations,hits

        if (density%block /= scan%block .or. scan%block /= angular_input%block) &
            call fail_file_io("Contract angular group",0,"Stale block density",scan%block)
        evaluations = density%evaluations
        hits = density%hits
        total = 0.0_real64
        if (present(absolute_sum)) absolute_sum = 0
        do
            call next_window(scan,window,clock)
            started = clock()
            do i = 1,window%count
                if (allocated(window%columns)) then
                    call density%lookup(window%positions(i),element,diagonal,window%columns(i))
                else
                    call density%lookup(window%positions(i),element,diagonal)
                end if
                term = element*window%values(i)
                if (.not. diagonal) term = term+term
                total = total+term
                if (present(absolute_sum)) absolute_sum = absolute_sum+abs(term)
            end do
            scan%accumulate_seconds = scan%accumulate_seconds+(clock()-started)
            if (window%last) exit
        end do
        scan%evaluations = scan%evaluations+(density%evaluations-evaluations)
        scan%hits = scan%hits+(density%hits-hits)
    end subroutine

    subroutine prepare_direct_map(block,window,density,available)
        integer, intent(in) :: block
        type(group_window), intent(inout) :: window
        type(block_density), intent(inout) :: density
        integer(int64), intent(in) :: available
        integer(int64) :: positions,n,needed
        integer :: status

        if (density%mode /= 'direct') return
        positions = angular_input%current%sparse_positions
        if (policy%mode == report_policy) then
            if (density_policy /= 'direct' .or. positions > column_map_limit) return
        end if
        n = min(size(window%values,kind=int64),angular_input%current%contribution_count)
        needed = map_bytes(positions,n)
        if (needed > available .or. needed < 0) then
            call report_fallback(block,'column map to lookup',needed,available)
            return
        end if
        allocate(window%columns(n),stat=status)
        if (status == 0) call angular_input%prepare_column_map(positions)
        if (status /= 0 .or. .not. allocated(angular_input%column_by_position)) then
            if (allocated(window%columns)) deallocate(window%columns)
            call report_fallback(block,'column map allocation failed, using lookup',needed,available)
            return
        end if
        density%bytes = needed
    end subroutine

    subroutine contract_channel(block,channel,eol,required,labels,values,stored,window,density,available,clock,report)
        integer, intent(in) :: block,channel
        logical, intent(in) :: eol,required(:)
        integer, intent(inout) :: labels(:)
        real(real64), intent(inout) :: values(:)
        integer(int64), intent(inout) :: stored
        type(group_window), intent(inout) :: window
        type(block_density), intent(inout) :: density
        integer(int64), intent(in) :: available
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        type(channel_scan) :: scan
        integer :: orbitals(4)
        real(real64) :: started

        call start_channel(scan,block,channel,clock)
        if (channel == 31) then
            started = clock()
            call density%prepare(block,eol,available)
            call prepare_direct_map(block,window,density,available)
            scan%precompute_seconds = clock()-started
            scan%evaluations = density%evaluations
        end if
        scan%density_mode = density%mode
        scan%density_bytes = density%bytes
        do while (next_group(scan,orbitals,clock))
            if (.not. any(required(orbitals))) then
                call skip_group(scan,clock)
                cycle
            end if
            stored = stored+1
            labels(stored) = scan%group%label
            call contract_group(scan,window,density,clock,values(stored))
        end do
        call report("contraction",0,scan)
    end subroutine
end module angular_group_operations
