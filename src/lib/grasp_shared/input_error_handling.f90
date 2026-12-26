! Reports input failures and invokes the caller's abort handler when provided.
module input_error_handling
    ! Module dependencies
    use grasp_parameters, only: max_path_length
    use, intrinsic :: iso_fortran_env, only: input_unit, error_unit, output_unit, iostat_end
    implicit none (type, external)

    ! Module interface
    private
    public :: open_required_file, fail_file_io, close_output, register_file_abort
    public :: set_file_error_reporter
    public :: fail_input_io, fail_input_answer, abort_input
    public :: track_staging, forget_staging, discard_staging
    public :: flush_answer_prompt, read_input_record, read_path_answer, check_path_length

    ! Procedure interfaces
    abstract interface
        subroutine abort_input()
            implicit none (type, external)
        end subroutine abort_input
        subroutine file_error_reporter(operation, status, message)
            implicit none (type, external)
            character(*), intent(in) :: operation, message
            integer, intent(in) :: status
        end subroutine
    end interface

    ! One process can be writing a mixing pass and a restart shard together.
    ! A fatal error in one path must not strand the other private output.
    type :: staged_file
        integer :: unit = -1
        character(:), allocatable :: path
    end type
    type(staged_file), allocatable :: pending(:)
    procedure(abort_input), pointer :: file_abort_handler => null()
    procedure(file_error_reporter), pointer :: report_file_error => null()
    integer :: file_rank = -1
contains

    ! Register only newly created staging files, never a borrowed unit or a
    ! published target. Release the entry before CLOSE can recycle its unit.
    subroutine track_staging(unit,path,status)
        integer, intent(in) :: unit
        character(*), intent(in) :: path
        integer, intent(out) :: status
        type(staged_file), allocatable :: larger(:)
        integer :: i,slot
        if (.not.allocated(pending)) then
            allocate(pending(2),stat=status)
            if (status /= 0) return
        end if
        slot = findloc(pending%unit,-1,dim=1)
        if (slot == 0) then
            slot = size(pending)+1
            allocate(larger(2*size(pending)),stat=status)
            if (status /= 0) return
            do i=1,size(pending)
                larger(i)%unit = pending(i)%unit
                call move_alloc(pending(i)%path,larger(i)%path)
            end do
            call move_alloc(larger,pending)
        end if
        allocate(character(len(path)) :: pending(slot)%path,stat=status)
        if (status /= 0) return
        pending(slot)%path = path
        pending(slot)%unit = unit
    end subroutine

    subroutine forget_staging(unit)
        integer, intent(in) :: unit
        integer :: slot
        if (.not.allocated(pending) .or. unit == -1) return
        slot = findloc(pending%unit,unit,dim=1)
        if (slot == 0) return
        pending(slot)%unit = -1
        deallocate(pending(slot)%path)
    end subroutine

    subroutine discard_staging()
        integer :: i,status,unit
        logical :: connected
        if (.not.allocated(pending)) return
        do i=1,size(pending)
            if (pending(i)%unit == -1 .or. .not.allocated(pending(i)%path)) cycle
            inquire(file=pending(i)%path,opened=connected,number=unit,iostat=status)
            if (status /= 0) cycle
            if (.not.connected) cycle
            if (unit /= pending(i)%unit) cycle
            close(unit,status="delete",iostat=status)
            if (status /= 0) write(error_unit,'(2a)') "Cannot remove staging file ",pending(i)%path
        end do
        deallocate(pending)
    end subroutine

    ! Common writers can be called from either serial programs or an MPI rank.
    subroutine register_file_abort(handler, rank)
        procedure(abort_input) :: handler
        integer, intent(in) :: rank
        file_abort_handler => handler
        file_rank = rank
    end subroutine

    ! Let a command format its own diagnostics without bypassing staging cleanup.
    subroutine set_file_error_reporter(reporter)
        procedure(file_error_reporter), optional :: reporter

        nullify(report_file_error)
        if (present(reporter)) report_file_error => reporter
    end subroutine

    subroutine fail_file_io(operation, status, message, block_index)
        character(*), intent(in) :: operation, message
        integer, intent(in) :: status
        integer, optional, intent(in) :: block_index

        if (associated(report_file_error)) then
            call report_file_error(operation, status, message)
        else
            write(error_unit, "(2a,i0,2a)") trim(operation), ", iostat=", status, " ", trim(message)
        end if
        if (present(block_index)) write(error_unit, "(a,i0)") "Symmetry block ", block_index
        if (file_rank >= 0) write(error_unit, "(a,i0)") "MPI rank ", file_rank
        flush(error_unit)
        call discard_staging()
        if (associated(file_abort_handler)) call file_abort_handler()
        error stop 1
    end subroutine

    ! Optional cache probes handle their own status and may fall back to recomputation.
    subroutine open_required_file(unit, path, action, status, form, access, position)
        integer, intent(out) :: unit
        character(*), intent(in) :: path, action, status
        character(*), optional, intent(in) :: form, access, position
        character(16) :: file_form, access_mode, initial_position
        integer :: io_status
        character(512) :: message

        file_form = "formatted"
        access_mode = "sequential"
        initial_position = "asis"
        if (present(form)) file_form = form
        if (present(access)) access_mode = access
        if (present(position)) initial_position = position
        open(newunit=unit, file=path, action=action, status=status, form=file_form, access=access_mode, &
            position=initial_position, iostat=io_status, iomsg=message)
        if (io_status /= 0) call fail_file_io("Opening "//trim(path)//" for "//action, io_status, message)
    end subroutine

    subroutine close_output(unit, context)
        integer, intent(in) :: unit
        character(*), intent(in) :: context
        integer :: status
        character(512) :: message

        close(unit, iostat=status, iomsg=message)
        if (status /= 0) call fail_file_io("Closing "//context, status, message)
    end subroutine

    subroutine flush_answer_prompt()
        flush(output_unit)
        flush(error_unit)
    end subroutine flush_answer_prompt

    ! Read through the record boundary, including a final record without a newline.
    subroutine read_input_record(unit, record, status, message)
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: record
        integer, intent(out) :: status
        character(*), intent(out) :: message
        character(256) :: chunk
        integer :: count

        record = ""
        do
            read(unit, "(a)", advance="no", size=count, iostat=status, iomsg=message) chunk
            if (count > 0) record = record//chunk(:count)
            if (status /= 0) exit
        end do
        if (is_iostat_eor(status)) status = 0
    end subroutine read_input_record

    subroutine check_path_length(source, actual, capacity, abort_handler)
        character(*), intent(in) :: source
        integer, intent(in) :: actual, capacity
        procedure(abort_input), optional :: abort_handler

        if (actual <= capacity) return
        write(error_unit, "(2a,i0,a,i0,a)") source, " path is too long: ", actual, " bytes, capacity ", capacity, " bytes"
        flush(error_unit)
        call discard_staging()
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine check_path_length

    ! Check the user's answer before substituting a possibly longer generated default.
    subroutine read_path_answer(path, source, abort_handler)
        character(:), allocatable, intent(out) :: path
        character(*), intent(in) :: source
        procedure(abort_input), optional :: abort_handler
        character(256) :: message
        integer :: status

        call flush_answer_prompt()
        call read_input_record(input_unit, path, status, message)
        if (status /= 0 .and. .not. (is_iostat_end(status) .and. len(path) > 0)) &
            call fail_input_answer(status, source, abort_handler)
        write(output_unit, "(a)") ""
        call check_path_length(source, len_trim(path), max_path_length, abort_handler)
    end subroutine read_path_answer

    subroutine fail_input_answer(status, question, abort_handler)
        integer, intent(in) :: status
        character(*), intent(in) :: question
        procedure(abort_input), optional :: abort_handler

        select case (status)
        case (iostat_end)
            write(error_unit, "(a)") "Error [Input] Unexpected end of input while reading "//trim(question)
        case (0)
            write(error_unit, "(a)") "Error [Input] No valid answer for "//trim(question)
        case default
            write(error_unit, "(a,i0,a)") "Error [Input] Could not read "//trim(question)//" (iostat=", status, ")"
        end select
        flush(error_unit)
        call discard_staging()
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_input_answer

    subroutine fail_input_io(status, unit, context, abort_handler)
        ! Arguments
        integer, intent(in) :: status, unit
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        integer :: inquiry_status
        logical :: unit_is_open, unit_has_name
        character(:), allocatable :: input_file_path

        ! A zero status identifies a caller-reported validation failure.
        if (status == 0) then
            write(error_unit, "(a,a,a,i0,a)") "Error [Input] Input I/O failure: ", trim(context), &
                "; unit=", unit, "; input validation failure"
        else
            write(error_unit, "(a,a,a,i0,a,i0)") "Error [Input] Input I/O failure: ", trim(context), &
                "; unit=", unit, "; iostat=", status
        end if
        ! A failed OPEN has no unit to inquire about.
        if (unit /= -1) then
            ! INQUIRE pads or truncates NAME without reporting the required length.
            allocate(character(max_path_length) :: input_file_path)
            do
                inquire(unit=unit, opened=unit_is_open, named=unit_has_name, name=input_file_path, iostat=inquiry_status)
                if (inquiry_status /= 0) exit
                if (.not. unit_is_open) exit
                if (.not. unit_has_name) exit
                if (len_trim(input_file_path) < len(input_file_path)) exit
                input_file_path = input_file_path//input_file_path
            end do
            if (inquiry_status == 0) then
                if (unit_is_open) then
                    if (unit_has_name) write(error_unit, "(a,a)") "Input file: ", trim(input_file_path)
                end if
            end if
        end if
        flush(error_unit)
        call discard_staging()
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_input_io

end module input_error_handling
