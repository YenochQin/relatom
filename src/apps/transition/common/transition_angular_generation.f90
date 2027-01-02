module transition_angular_generation
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use sort_transition_angular_coefficients_interface, only: transition_block_counts, emit_transition_pair
    use binary_stream_writer, only: stream_writer
    use transition_basis_blocks, only: block_directory, multipole_run, transition_block, active
    use transition_multipoles, only: multipole
    use transition_angular_cache, only: read_angular_block, cutoff, open_cache, begin_cache, seal_cache
    use transition_coordination, only: agree_transition, grant_transition, checkpoint_shards, plan_generation
    use input_error_handling, only: forget_staging
    implicit none (type, external)

    ! Module interface
    private
    public :: emit_tensor_pair
    public :: prepare_angular_coefficients, read_angular_block, sum_angular_sort_counts

    abstract interface
        subroutine sum_angular_sort_counts(counts)
            import :: int64
            implicit none (type, external)
            integer(int64), intent(inout) :: counts(:)
        end subroutine sum_angular_sort_counts
    end interface
contains

    ! Stage a complete CSF pair only after checking every active tensor value.
    ! A transfer uses just the first value. Equal occupations use orbital order.
    subroutine emit_tensor_pair(counts,scratch,initial,final,bra,ket,left,right,values)
        use ieee_arithmetic, only: ieee_is_finite
        use grasp_parameters, only: orbital_index_radix, max_orbitals
        use orbital_csf_basis, only: orbital_count
        type(transition_block_counts), intent(inout) :: counts
        type(stream_writer), intent(inout) :: scratch
        integer, intent(in) :: initial,final,bra,ket,left,right
        real(real64), intent(in) :: values(orbital_count)
        integer :: labels(max_orbitals),n,j
        real(real64) :: terms(max_orbitals)
        character(128) :: message

        n = 0
        do j = 1,merge(orbital_count,1,left == right)
            if (.not.ieee_is_finite(values(j))) then
                write(message,'(a,i0,a,i0,a,i0,a,i0)') "Blocks ",initial," -> ",final,", rows ",bra," -> ",ket
                call scratch%fail("Non-finite transition angular coefficient",trim(message))
                return
            end if
            if (abs(values(j)) <= cutoff) cycle
            n = n+1
            labels(n) = merge(j*orbital_index_radix+j,left*orbital_index_radix+right,left == right)
            terms(n) = values(j)
        end do
        if (n > 0) call emit_transition_pair(counts,scratch,bra,ket,labels(:n),terms(:n))
    end subroutine emit_tensor_pair

    ! Probe the complete request before opening any writer. The local missing
    ! list controls generation only, never the order of collective operations.
    subroutine prepare_angular_coefficients(ops,blocks,name,runs,process_layout,reduce_angular_counts,agree,grant)
        use calculation_input_defaults, only: angular_output_dump_flag
        type(multipole), intent(in) :: ops(:)
        type(block_directory), intent(in) :: blocks
        character(*), intent(in) :: name(2)
        type(multipole_run), intent(inout) :: runs(:)
        integer, intent(in), optional :: process_layout(2)
        procedure(sum_angular_sort_counts), optional :: reduce_angular_counts
        procedure(agree_transition), optional :: agree
        procedure(grant_transition), optional :: grant

        type :: cache_header
            character(:), allocatable :: bytes
        end type
        type(cache_header) :: headers(size(ops))
        type(stream_writer) :: outputs(size(ops))
        integer :: missing(size(ops)), n, k, last_pair, status, ranks, rank, slots
        integer(int64) :: scatter_limit

        ranks = 1
        rank = -1
        if (present(process_layout)) then
            ranks = process_layout(1)
            rank = process_layout(2)
        end if
        n = 0
        last_pair = 1 + size(blocks%initial)*size(blocks%final)
        do k = 1,size(ops)
            if (runs(k)%selection /= active) cycle
            call open_cache(name,ops(k),blocks,ranks,rank,runs(k),headers(k)%bytes,outputs(k))
            if (outputs(k)%error%code /= 0) exit
            allocate(runs(k)%counts(last_pair+ranks),source=0_int64,stat=status)
            if (status /= 0) then
                call outputs(k)%fail("Transition counts","Cannot allocate summary",status)
                exit
            end if
            if (runs(k)%local_hit) then
                runs(k)%counts(last_pair+1+max(0,rank)) = 1
            else
                n = n+1
                missing(n) = k
                runs(k)%counts(1) = 1
            end if
        end do
        call checkpoint_shards("Probe",ops,runs,outputs,agree)
        call plan_generation(blocks,runs,missing(:n),ranks,rank,grant,slots,scatter_limit)
        if (n > 0) call generate_missing()
        call checkpoint_shards("Prepare",ops,runs,outputs,agree)

        ! No shard is published until every rank has obtained all its readers.
        do k = 1,size(ops)
            if (runs(k)%selection /= active) cycle
            if (present(reduce_angular_counts)) call reduce_angular_counts(runs(k)%counts)
            if (.not.runs(k)%local_hit .and. angular_output_dump_flag == 1) then
                call forget_staging(runs(k)%unit)
                call outputs(k)%publish()
            end if
            call checkpoint_shards("Publish",ops,runs,outputs,agree)
            if (rank <= 0) call report_sorted_coefficients(ops(k),runs(k),blocks,last_pair,rank,ranks, &
                present(reduce_angular_counts))
            deallocate(runs(k)%counts)
        end do
    contains
        subroutine generate_missing()
            integer :: i, f, slot, j, index

            do j = 1,n
                index = missing(j)
                call begin_cache(outputs(index),runs(index)%path,headers(index)%bytes)
                if (outputs(index)%error%code /= 0) return
            end do
            slot = 1
            do i = 1,size(blocks%initial)
                do f = 1,size(blocks%final)
                    slot = slot+1
                    call generate_block(ops,runs,outputs,missing(:n),blocks%initial(i),blocks%final(f), &
                        slot,ranks,rank,slots,scatter_limit)
                    if (any(outputs%error%code /= 0)) return
                end do
            end do
            do j = 1,n
                index = missing(j)
                call seal_cache(outputs(index),runs(index)%unit,headers(index)%bytes)
                if (outputs(index)%error%code /= 0) return
            end do
        end subroutine generate_missing
    end subroutine prepare_angular_coefficients

    ! The directory has checked the symmetry of every row. Intersect the block
    ! selection with the local misses before allocating per-operator storage.
    subroutine generate_block(ops,runs,outputs,missing,bra,ket,slot,ranks,rank,slots,scatter_limit)
        type(multipole), intent(in) :: ops(:)
        type(multipole_run), intent(inout) :: runs(:)
        type(stream_writer), intent(inout) :: outputs(:)
        integer, intent(in) :: missing(:),slot,ranks,rank,slots
        type(transition_block), intent(in) :: bra,ket
        integer(int64), intent(in) :: scatter_limit
        integer :: selected(size(missing)),n,j,k

        n = 0
        do j = 1,size(missing)
            k = missing(j)
            associate (entry => runs(k)%angular(bra%index,ket%index))
                entry%first = outputs(k)%tell()
                if (runs(k)%allowed(bra%index,ket%index) .and. max(0,rank) < bra%csfs) then
                    n = n+1
                    selected(n) = k
                else
                    ! A failed probe may have populated a prefix of the index.
                    entry%terms = 0
                    entry%groups = 0
                    call outputs(k)%append([bra%index,ket%index,0])
                    if (outputs(k)%error%code /= 0) return
                    entry%after = outputs(k)%tell()
                end if
            end associate
        end do
        if (n == 0) return
        call generate_selected(ops,runs,outputs,selected(:n),bra,ket,slot,ranks,rank,slots,scatter_limit)
    end subroutine generate_block

    subroutine generate_selected(ops,runs,outputs,selected,bra,ket,slot,ranks,rank,slots,scatter_limit)
        use csf_progress, only: csf_progress_reporter
        use transition_group_output, only: block_work, finish_generation, measure_sort
        use grasp_parameters, only: max_orbitals
        use one_electron_tensor_coefficients, only: calculate_selected_tensors
        use sort_transition_angular_coefficients_interface, only: begin_transition_block
        type(multipole), intent(in) :: ops(:)
        type(multipole_run), intent(inout) :: runs(:)
        type(stream_writer), intent(inout) :: outputs(:)
        integer, intent(in) :: selected(:),slot,ranks,rank,slots
        type(transition_block), intent(in) :: bra,ket
        integer(int64), intent(in) :: scatter_limit

        type(csf_progress_reporter) :: progress
        type(block_work) :: work
        logical :: coupled
        integer(int64) :: start,stop
        type(transition_block_counts) :: counts(size(selected))
        type(stream_writer) :: scratch(size(selected))
        integer :: orders(size(selected)),left(size(selected)),right(size(selected))
        real(real64) :: values(max_orbitals,size(selected))
        integer :: i,f,j,k,n,capacity
        character(48) :: phase

        n = size(selected)
        do j = 1,n
            k = selected(j)
            orders(j) = ops(k)%rank
            capacity = slots/n + merge(1,0,j <= mod(slots,n))
            call begin_transition_block(counts(j),outputs(k),capacity)
            if (outputs(k)%error%code /= 0) return
        end do
        phase = "Transition joint angular coefficients"
        if (n == 1) phase = "Transition "//ops(selected(1))%name//" angular coefficients"
        do i = bra%first+max(0,rank),bra%last,ranks
            if (rank <= 0) call progress%report(phase,bra%index,i-bra%first+1,bra%csfs, &
                distributed=rank >= 0,final_block_index=ket%index)
            do f = ket%first,ket%last
                call calculate_selected_tensors(orders,i,f,coupled,left,right,values)
                work%visited = work%visited+1
                if (.not.coupled) cycle
                work%prepared = work%prepared+1
                do j = 1,n
                    if (left(j) == 0) cycle
                    call emit_tensor_pair(counts(j),scratch(j),bra%index,ket%index,i-bra%first+1,f-ket%first+1, &
                        left(j),right(j),values(:,j))
                    if (scratch(j)%error%code /= 0) then
                        call forward_error(scratch(j),outputs(selected(j)))
                        call abort_scratch()
                        return
                    end if
                end do
            end do
        end do
        do j = 1,n
            k = selected(j)
            if (measure_sort) call system_clock(start)
            call finish_block(counts(j),scratch(j),outputs(k),runs(k),bra%index,ket%index,slot,scatter_limit)
            if (outputs(k)%error%code /= 0) then
                call abort_scratch()
                return
            end if
            if (measure_sort) then
                call system_clock(stop)
                work%sort_ticks(j) = stop-start
            end if
        end do
        call finish_generation(work,rank,ranks,bra,ket,selected,ops,runs)
    contains
        subroutine abort_scratch()
            integer :: index
            do index = 1,n
                if (scratch(index)%handle() /= -1) call scratch(index)%abort()
            end do
        end subroutine abort_scratch
    end subroutine generate_selected

    subroutine forward_error(scratch,output)
        type(stream_writer), intent(in) :: scratch
        type(stream_writer), intent(inout) :: output
        call output%fail(scratch%error%operation,scratch%error%message,scratch%error%code)
    end subroutine forward_error

    subroutine finish_block(counts,scratch,output,run,i,f,slot,scatter_limit)
        use sort_transition_angular_coefficients_interface, only: sort_transition_angular_coefficients
        type(transition_block_counts), intent(inout) :: counts
        type(stream_writer), intent(inout) :: scratch,output
        type(multipole_run), intent(inout) :: run
        integer, intent(in) :: i,f,slot
        integer(int64), intent(in) :: scatter_limit
        integer :: unit,status

        unit = -1
        if (scratch%handle() /= -1) then
            call scratch%release_unit(unit)
            if (scratch%error%code /= 0) then
                call forward_error(scratch,output)
                return
            end if
        end if
        associate (entry => run%angular(i,f))
            call sort_transition_angular_coefficients(counts,unit,output,run%counts(slot),i,f,entry%groups, &
                scatter_limit=scatter_limit)
            if (output%error%code == 0) entry%terms = int(run%counts(slot))
            entry%after = output%tell()
        end associate
        if (unit /= -1) then
            close(unit,iostat=status)
            if (status /= 0) call output%fail("Close transition scratch","Close failed",status)
        end if
    end subroutine finish_block

    subroutine report_sorted_coefficients(op,run,blocks,last_pair,rank,ranks,reduced)
        use iso_fortran_env, only: output_unit
        use biorthogonal_state_files, only: report_cache_hits
        use calculation_input_defaults, only: angular_output_dump_flag
        type(multipole), intent(in) :: op
        type(multipole_run), intent(inout) :: run
        type(block_directory), intent(in) :: blocks
        integer, intent(in) :: last_pair,rank,ranks
        logical, intent(in) :: reduced
        integer :: initial,final,slot

        call report_cache_hits(run%path,run%counts(last_pair+1:))
        if (run%counts(1) == 0 .or. (rank == 0 .and. .not.reduced)) return
        if (angular_output_dump_flag == 1) run%written = int(run%counts(1))
        write(output_unit,'(3a,/,a,i0)') "Transition ",op%name," angular coefficients sorted", &
            "coefficients  = ",sum(run%counts(2:last_pair))
        if (rank == 0) write(output_unit,'(a,i0,a,i0)') "ranks rebuilt = ",run%counts(1),"/",ranks
        slot = 1
        do initial = 1,size(blocks%initial)
            do final = 1,size(blocks%final)
                slot = slot+1
                write(output_unit,'(a,i0,a,i0,a,i0)') "  Blocks ",initial," -> ",final, &
                    "  coefficients = ",run%counts(slot)
            end do
        end do
        flush(output_unit)
    end subroutine report_sorted_coefficients
end module transition_angular_generation
