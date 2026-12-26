! Rank-local diagnostics. No collective is added, including on a partial cache hit.
module biorthogonal_profile
    use iso_fortran_env, only: int64, real64, output_unit
    implicit none (type, external)
    private
    public :: profile_enabled, start_profile, profile_start, profile_stop, report_generation, report_transform
    public :: pair_filter, angular, emission, scratch_read, counting_sort, sorted_write, sorted_read, transform, reduction
    public :: replay_scratch, report_cache, report_group, report_window

    integer, parameter :: pair_filter=1, angular=2, emission=3, scratch_read=4, counting_sort=5, sorted_write=6
    integer, parameter :: sorted_read=7, transform=8, reduction=9, cache_probe=10
    logical, protected :: profile_enabled = .false.
    logical :: replay_enabled = .false.
    logical, protected, public :: trace_enabled = .false.
    public :: trace_occupation, trace_vector, trace_records, begin_group
    integer :: side, rank, active_block, active_group
    integer(int64) :: ticks(10), started(10), rate
contains
    subroutine start_profile(state_side, process_rank)
        integer, intent(in) :: state_side, process_rank
        character(16) :: mode
        call get_environment_variable("RELATOM_BIORTH_PROFILE", mode)
        replay_enabled = mode == "replay"
        trace_enabled = mode == "trace"
        profile_enabled = mode == "1" .or. replay_enabled .or. trace_enabled
        if (.not.profile_enabled) return
        side = state_side
        rank = process_rank
        ticks = 0
        call system_clock(count_rate=rate)
        call profile_start(cache_probe)
    end subroutine

    subroutine profile_start(stage)
        integer, intent(in) :: stage
        call system_clock(started(stage))
    end subroutine

    subroutine profile_stop(stage)
        integer, intent(in) :: stage
        integer(int64) :: now
        call system_clock(now)
        ticks(stage) = ticks(stage) + (now - started(stage))
    end subroutine

    subroutine report_cache(hit, saved)
        logical, intent(in) :: hit, saved
        call profile_stop(cache_probe)
        write(output_unit,'(a,2(1x,i0),2(1x,l1),1x,es16.8)') "BIO_CACHE", side, rank, hit, saved, &
            real(ticks(cache_probe),real64)/rate
    end subroutine

    subroutine report_generation(block_index, rows, visited, calls, counts)
        integer, intent(in) :: block_index, rows
        integer(int64), intent(in) :: counts(:)
        integer(int64), intent(in) :: visited, calls
        write(output_unit,'(a,7(1x,i0),6(1x,es16.8))') "BIO_GENERATE", side, rank, block_index, &
            int(rows,int64)*rows, visited, calls, sum(int(counts,int64)), real(ticks(1:6),real64)/rate
        ticks(1:6) = 0
    end subroutine

    subroutine report_group(block_index, group, records, workspace_bytes)
        integer, intent(in) :: block_index, group
        integer(int64), intent(in) :: records
        integer(int64), intent(in) :: workspace_bytes
        write(output_unit,'(a,6(1x,i0))') "BIO_GROUP", side, rank, block_index, group, records, workspace_bytes
    end subroutine

    subroutine report_window(capacity, loads, records)
        integer, intent(in) :: capacity
        integer(int64), intent(in) :: loads, records
        write(output_unit,'(a,7(1x,i0))') "BIO_WINDOW", side,rank,active_block,active_group,capacity,loads,16_int64*records
    end subroutine

    subroutine report_transform(block_index, group, integrals, coefficients)
        integer, intent(in) :: block_index, group
        integer(int64), intent(in) :: integrals, coefficients
        write(output_unit,'(a,6(1x,i0),3(1x,es16.8))') "BIO_TRANSFORM", side, rank, block_index, group, &
            integrals, coefficients, real([ticks(sorted_read),ticks(transform)-ticks(reduction),ticks(reduction)],real64)/rate
        ticks(sorted_read:reduction) = 0
    end subroutine

    subroutine begin_group(block_index, group)
        integer, intent(in) :: block_index, group
        active_block = block_index
        active_group = group
        call profile_start(sorted_read)
    end subroutine

    subroutine trace_records(block_index, group, bra, ket, pairs, values)
        integer, intent(in) :: block_index, group, bra(:), ket(:), pairs(:)
        real(real64), intent(in) :: values(:)
        integer(int64) :: i
        do i = 1,size(values,kind=int64)
            write(output_unit,'(a,8(1x,i0),1x,z16.16)') "BIO_RECORD", side, rank, block_index, group, &
                i, bra(i), ket(i), pairs(i), transfer(values(i),0_int64)
        end do
    end subroutine

    subroutine trace_occupation(shell, row, occupation, factor)
        integer, intent(in) :: shell, row, occupation
        real(real64), intent(in) :: factor
        write(output_unit,'(a,7(1x,i0),1x,z16.16)') "BIO_OCCUPATION", side, rank, active_block, active_group, &
            shell, row, occupation, transfer(factor,0_int64)
    end subroutine

    subroutine trace_vector(stage, shell, order, vector)
        character(*), intent(in) :: stage
        integer, intent(in) :: shell, order
        real(real64), intent(in) :: vector(:,:)
        integer :: root, row
        do root = 1,size(vector,2)
            do row = 1,size(vector,1)
                write(output_unit,'(a,8(1x,i0),1x,z16.16)') "BIO_VECTOR "//stage, side, rank, active_block, active_group, &
                    shell, order, root, row, transfer(vector(row,root),0_int64)
            end do
        end do
    end subroutine

    ! Replay the frozen pre-sort arrays on a separate unit, without modifying the solver's arrays.
    subroutine replay_scratch(block_index, group, bra, ket, pairs, values)
        integer, intent(in) :: block_index, group, bra(:), ket(:), pairs(:)
        real(real64), intent(in) :: values(:)
        integer :: unit, b, k, label
        integer(int64) :: i
        integer(int64) :: start, written, finish
        real(real64) :: weight
        if (.not.replay_enabled) return
        open(newunit=unit, status="scratch",access="stream", form="unformatted", action="readwrite")
        call system_clock(start)
        do i = 1,size(values,kind=int64)
            write(unit) bra(i), ket(i), pairs(i), values(i)
        end do
        rewind(unit)
        call system_clock(written)
        do i = 1,size(values,kind=int64)
            read(unit) b, k, label, weight
            if (b /= bra(i) .or. k /= ket(i) .or. label /= pairs(i) .or. &
                transfer(weight,0_int64) /= transfer(values(i),0_int64)) error stop "biorthogonal scratch replay mismatch"
        end do
        call system_clock(finish)
        close(unit)
        write(output_unit,'(a,5(1x,i0),2(1x,es16.8))') "BIO_REPLAY", side, rank, block_index, group, size(values), &
            real([written-start,finish-written],real64)/rate
    end subroutine
end module biorthogonal_profile
