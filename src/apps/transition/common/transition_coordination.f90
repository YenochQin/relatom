! Collective boundaries for one multipole. Serial callers omit both callbacks.
module transition_coordination
    use iso_fortran_env, only: int64, error_unit
    use binary_stream_writer, only: stream_writer
    use input_error_handling, only: discard_staging, fail_file_io, forget_staging
    implicit none (type, external)
    private
    public :: close_transition_reader, agree_transition, grant_transition, checkpoint, plan_generation, plan_contraction

    abstract interface
        subroutine agree_transition(success)
            implicit none (type, external)
            logical, intent(inout) :: success
        end subroutine
        subroutine grant_transition(stage, code, mandatory, demand, granted)
            import :: int64
            implicit none (type, external)
            character(*), intent(in) :: stage
            integer, intent(in) :: code
            integer(int64), intent(in) :: mandatory, demand
            integer(int64), intent(out) :: granted
        end subroutine
    end interface
contains
    ! Disarm cleanup before CLOSE can recycle the unit. Preserve the original failure.
    subroutine close_transition_reader(reader)
        integer, intent(inout) :: reader
        integer :: status

        if (reader == -1) return
        call forget_staging(reader)
        close(reader,iostat=status)
        reader = -1
        if (status /= 0) then
            write(error_unit,'(a,i0)') "Close failed during transition cleanup, iostat=",status
            flush(error_unit)
        end if
    end subroutine close_transition_reader

    ! No rank may leave a recoverable boundary before peers have discarded
    ! their private staging paths. Published targets are no longer owned.
    subroutine checkpoint(stage, writer, agree, reader)
        character(*), intent(in) :: stage
        type(stream_writer), intent(inout) :: writer
        procedure(agree_transition), optional :: agree
        integer, optional, intent(inout) :: reader
        logical :: success

        success = writer%error%code == 0
        if (present(agree)) call agree(success)
        if (success) return
        if (present(reader)) call close_transition_reader(reader)
        call writer%abort()
        if (writer%error%code /= 0) then
            associate (err => writer%error)
                write(error_unit,'(6a,i0,2a)') trim(stage)," ",err%operation," ",err%path," iostat=",err%code," ",err%message
            end associate
            flush(error_unit)
        end if
        call discard_staging()
        if (present(agree)) call agree(success)
        call fail_file_io(stage,1,"Transition stage failed")
    end subroutine checkpoint

    ! The grant is shared by the optional tail and the current block scatter.
    ! Request a ceiling, not a mandatory allocation for the dense pair space.
    subroutine plan_generation(code, blocks, run, ranks, rank, grant, slots, scatter_limit)
        use transition_basis_blocks, only: block_directory, multipole_run
        use transition_pair_staging, only: transition_batch_capacity, spill_buffer_bytes
        use orbital_csf_basis, only: orbital_count
        use memory_budget, only: mib
        integer, intent(in) :: code, ranks, rank
        type(block_directory), intent(in) :: blocks
        type(multipole_run), intent(in) :: run
        procedure(grant_transition), optional :: grant
        integer, intent(out) :: slots
        integer(int64), intent(out) :: scatter_limit
        integer :: i, f
        integer(int64) :: rows, pairs, required, demand, room

        slots = 0
        scatter_limit = huge(0_int64)
        if (.not.run%local_hit) slots = transition_batch_capacity()
        if (.not.present(grant)) return
        required = 0
        demand = 0
        if (.not.run%local_hit) then
            required = mib + spill_buffer_bytes + 16_int64*orbital_count**2 + 12_int64*orbital_count
            pairs = 0
            do i = 1,size(blocks%initial)
                rows = (int(blocks%initial(i)%csfs,int64)+ranks-1-max(0,rank))/ranks
                do f = 1,size(blocks%final)
                    if (run%allowed(i,f)) pairs = max(pairs,rows*blocks%final(f)%csfs)
                end do
            end do
            if (pairs == 0) slots = 0
            demand = 16_int64*min(int(huge(0),int64),min(int(huge(0),int64),pairs)*orbital_count)
        end if
        call grant("transition-generation",code,required,demand+24_int64*slots,room)
        ! Prefer spilling over reserving memory needed for an unknown scatter.
        slots = int(min(int(slots,int64),max(0_int64,room-demand)/24))
        scatter_limit = room-24_int64*slots
    end subroutine plan_generation

    ! Both sides' level vectors coexist. Account for the largest reader buffer,
    ! and for temporary overlap when growing a parallel coefficient array.
    subroutine plan_contraction(code, blocks, run, grant)
        use transition_basis_blocks, only: block_directory, multipole_run, transition_block
        use transition_matrix_workspace, only: transition_coefficient_capacity, packed_transition_integral_labels
        use mixing_file_format, only: coefficient_buffer_capacity
        use memory_budget, only: checked_add
        integer, intent(in) :: code
        type(block_directory), intent(in) :: blocks
        type(multipole_run), intent(in) :: run
        procedure(grant_transition), optional :: grant
        integer(int64) :: capacity, extra, workspace, reader, ignored, initial, final
        integer :: groups

        if (.not.present(grant)) return
        if (transition_coefficient_capacity < 1) &
            call fail_file_io("Transition contraction",1,"Uninitialized transition angular workspace")
        capacity = transition_coefficient_capacity
        do while (capacity < maxval(run%angular%terms))
            capacity = 2*capacity
        end do
        extra = 0
        if (capacity > transition_coefficient_capacity) extra = 20*capacity
        groups = maxval(run%angular%groups)
        if (allocated(packed_transition_integral_labels)) then
            if (size(packed_transition_integral_labels) >= groups) groups = 0
        end if
        reader = 16384
        call side_cost(blocks%initial,initial)
        call side_cost(blocks%final,final)
        workspace = checked_add(checked_add(initial,final),extra+8_int64*groups+4+reader)
        call grant("transition-contraction",code,workspace,0_int64,ignored)
    contains
        subroutine side_cost(side, peak)
            type(transition_block), intent(in) :: side(:)
            integer(int64), intent(out) :: peak
            integer(int64) :: entries
            integer :: i

            peak = 0
            do i = 1,size(side)
                associate (b => side(i))
                    entries = int(b%csfs,int64)*b%levels
                    if (entries > huge(0)) call fail_file_io("Transition mix",1,"Level offset capacity exceeded",i)
                    peak = max(peak,8*entries+20_int64*b%levels)
                    reader = max(reader,16_int64*b%levels,8_int64*min(b%csfs,coefficient_buffer_capacity))
                end associate
            end do
        end subroutine side_cost
    end subroutine plan_contraction
end module transition_coordination
