! Rank-local ANG-CSFS traversal. Neither operation performs a reduction.
module angular_group_operations
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input
    use angular_window_operations, only: window_result,evaluate_windows,wall_clock
    use angular_window_storage, only: structure_bytes
    use input_error_handling, only: fail_file_io
    use contraction_budget, only: density_policy
    implicit none (type, external)
    private
    public :: channel_scan, channel_report, wall_clock, add_angular_matrix
    public :: scan_window_block,window_result

    type :: channel_scan
        character(8) :: density_mode = ""
        integer(int64) :: evaluations = 0, hits = 0, density_bytes = 0
        real(real64) :: precompute_seconds = 0
        integer :: block, channel
        integer(int64) :: groups_read = 0, groups_skipped = 0, contributions = 0, skipped_contributions = 0
        integer(int64) :: bytes_read = 0, bytes_skipped = 0, directory_bytes = 0, sparse_bytes = 0
        integer(int64) :: payload_reads = 0, largest_group_contribution_count = 0
        real(real64) :: directory_seconds = 0, decode_seconds = 0, payload_seconds = 0
        real(real64) :: accumulate_seconds = 0, radial_seconds = 0, skip_seconds = 0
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
        type(window_result) :: radial_table

        if (angular_input%block /= block .or. size(values,kind=int64) /= angular_input%current%sparse_positions) &
            call fail_file_io("Angular matrix",0,"Wrong block or matrix extent",block)
        call scan_window_block(block,0,radial_table,clock,report,read_capacity,matrix=values)
    end subroutine
end module angular_group_operations
