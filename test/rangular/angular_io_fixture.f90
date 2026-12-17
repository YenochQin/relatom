! Independent Fortran fixture for angular temporary-channel I/O replay (Plan 0023-1 A3 / parent B3).
! See test/rangular/test_angular_io_fixture.py for the scenario driver and checks.
program angular_io_fixture
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64, error_unit, output_unit
    implicit none (type, external)

    type :: options
        integer :: payload = 20
        integer :: count = 0
        integer :: batch = 1
        integer :: seed = 17
        character(len=512) :: path = "angular_io.tmp"
        character(len=512) :: channels = ""
    end type options

    character(len=64) :: mode
    type(options) :: opt
    integer :: argument_count
    logical :: verified

    argument_count = command_argument_count()
    if (argument_count < 1) error stop "angular_io_fixture requires a mode"
    call get_command_argument(1, mode)
    call parse_options(argument_count, opt)
    select case (trim(mode))
    case ("construct")
        call run_construct(opt)
    case ("sort-only")
        call run_sort_only(opt)
    case ("write-read")
        call run_write_read(opt)
    case ("full")
        call run_full(opt)
    case ("interleaved")
        call run_interleaved(opt)
    case ("same-write")
        call run_same_write(opt)
    case ("same-sequential")
        call run_same_sequential(opt)
    case ("same-stream")
        call run_same_stream(opt)
    case ("short-read")
        call run_short_read(opt)
    case ("close-failure")
        call run_close_failure(opt)
    case default
        write(error_unit, '(a,a)') "unknown angular_io_fixture mode: ", trim(mode)
        error stop 1
    end select
    call emit_logical("status_ok", verified)

contains

    subroutine parse_options(argument_count, opt)
        integer, intent(in) :: argument_count
        type(options), intent(out) :: opt
        character(len=256) :: argument, value
        integer :: argument_index, status
        argument_index = 2
        do while (argument_index <= argument_count)
            call get_command_argument(argument_index, argument)
            if (argument_index + 1 > argument_count) error stop "missing option value"
            call get_command_argument(argument_index + 1, value)
            select case (trim(argument))
            case ("--payload")
                read(value, *, iostat=status) opt%payload
                if (status /= 0 .or. (opt%payload /= 12 .and. opt%payload /= 20)) &
                    error stop "--payload must be 12 or 20"
            case ("--count")
                read(value, *, iostat=status) opt%count
                if (status /= 0 .or. opt%count < 0) error stop "--count must be nonnegative"
            case ("--batch")
                read(value, *, iostat=status) opt%batch
                if (status /= 0 .or. opt%batch < 1) error stop "--batch must be positive"
            case ("--seed")
                read(value, *, iostat=status) opt%seed
                if (status /= 0) error stop "--seed must be an integer"
            case ("--path")
                opt%path = trim(value)
            case ("--channels")
                opt%channels = trim(value)
            case default
                write(error_unit, '(2a)') "unknown fixture option: ", trim(argument)
                error stop 1
            end select
            argument_index = argument_index + 2
        end do
    end subroutine parse_options

    subroutine emit_int(name, value)
        character(*), intent(in) :: name
        integer, intent(in) :: value
        write(output_unit, '(a,1x,i0)') name, value
    end subroutine emit_int

    subroutine emit_int64(name, value)
        character(*), intent(in) :: name
        integer(int64), intent(in) :: value
        write(output_unit, '(a,1x,i0)') name, value
    end subroutine emit_int64

    subroutine emit_real(name, value)
        character(*), intent(in) :: name
        real(real64), intent(in) :: value
        write(output_unit, '(a,1x,es24.16e3)') name, value
    end subroutine emit_real

    subroutine emit_logical(name, value)
        character(*), intent(in) :: name
        logical, intent(in) :: value
        write(output_unit, '(a,1x,i0)') name, merge(1, 0, value)
    end subroutine emit_logical

    subroutine emit_hex(name, value)
        character(*), intent(in) :: name
        integer(int64), intent(in) :: value
        write(output_unit, '(a,1x,z16.16)') name, value
    end subroutine emit_hex

    pure function next_state(state) result(updated)
        integer(int64), intent(in) :: state
        integer(int64) :: updated
        updated = mod(state*1103515245_int64 + 12345_int64, 2147483648_int64)
    end function next_state

    subroutine fill_record(channel, index, seed, column, second, label, value)
        integer, intent(in) :: channel, index, seed
        integer(int32), intent(out) :: column, second, label
        real(real64), intent(out) :: value
        integer(int64) :: state
        state = mod(int(seed, int64) + int(channel, int64)*7919_int64 + int(index, int64)*104729_int64, &
            2147483647_int64)
        state = next_state(state)
        column = int(mod(state, 997_int64), int32) + 1_int32
        state = next_state(state)
        second = int(mod(state, 1000003_int64), int32) + 1_int32
        state = next_state(state)
        label = int(mod(state, 100000_int64), int32) + 1_int32
        state = next_state(state)
        value = real(mod(state, 2000001_int64) - 1000000_int64, real64)/1024.0_real64
    end subroutine fill_record

    pure function mix_hash(previous, word) result(updated)
        integer(int64), intent(in) :: previous, word
        integer(int64) :: updated
        updated = ieor(previous, word)
        updated = ior(ishft(updated, 13), ishft(updated, -51))
        updated = ieor(updated, ishft(updated, 29))
    end function mix_hash

    pure function sequence_checksum(columns, seconds, labels, values, payload) result(checksum)
        integer(int32), intent(in) :: columns(:), seconds(:), labels(:)
        real(real64), intent(in) :: values(:)
        integer, intent(in) :: payload
        integer(int64) :: checksum
        integer :: index
        checksum = 1469598103934665603_int64
        do index = 1, size(columns)
            checksum = mix_hash(checksum, int(columns(index), int64))
            checksum = mix_hash(checksum, int(seconds(index), int64))
            checksum = mix_hash(checksum, int(labels(index), int64))
            if (payload == 20) checksum = mix_hash(checksum, transfer(values(index), 0_int64))
        end do
    end function sequence_checksum

    subroutine generate_sequence(count, seed, payload, columns, seconds, labels, values)
        integer, intent(in) :: count, seed, payload
        integer(int32), allocatable, intent(out) :: columns(:), seconds(:), labels(:)
        real(real64), allocatable, intent(out) :: values(:)
        integer :: index
        allocate(columns(count), seconds(count), labels(count), values(count))
        do index = 1, count
            call fill_record(30, index, seed, columns(index), seconds(index), labels(index), values(index))
            if (payload == 12) values(index) = 0.0_real64
        end do
    end subroutine generate_sequence

    subroutine verify_sequence(columns, seconds, labels, values, payload, seed, channel, valid)
        integer(int32), intent(in) :: columns(:), seconds(:), labels(:)
        real(real64), intent(in) :: values(:)
        integer, intent(in) :: payload, seed, channel
        logical, intent(out) :: valid
        integer :: index
        integer(int32) :: expected_column, expected_second, expected_label
        real(real64) :: expected_value
        valid = .true.
        do index = 1, size(columns)
            call fill_record(channel, index, seed, expected_column, expected_second, expected_label, expected_value)
            if (columns(index) /= expected_column .or. seconds(index) /= expected_second .or. &
                labels(index) /= expected_label) then
                valid = .false.
                return
            end if
            if (payload == 20) then
                if (transfer(values(index), 0_int64) /= transfer(expected_value, 0_int64)) then
                    valid = .false.
                    return
                end if
            end if
        end do
    end subroutine verify_sequence

    subroutine read_io_counters(rchar, wchar, syscr, syscw, read_bytes, write_bytes)
        integer(int64), intent(out) :: rchar, wchar, syscr, syscw, read_bytes, write_bytes
        integer :: unit, status
        character(128) :: line
        rchar = -1_int64
        wchar = -1_int64
        syscr = -1_int64
        syscw = -1_int64
        read_bytes = -1_int64
        write_bytes = -1_int64
        open(newunit=unit, file='/proc/self/io', status='old', action='read', iostat=status)
        if (status /= 0) return
        do
            read(unit, '(a)', iostat=status) line
            if (status /= 0) exit
            if (index(line, 'rchar:') == 1) call parse_counter(line, rchar)
            if (index(line, 'wchar:') == 1) call parse_counter(line, wchar)
            if (index(line, 'syscr:') == 1) call parse_counter(line, syscr)
            if (index(line, 'syscw:') == 1) call parse_counter(line, syscw)
            if (index(line, 'read_bytes:') == 1) call parse_counter(line, read_bytes)
            if (index(line, 'write_bytes:') == 1) call parse_counter(line, write_bytes)
        end do
        close(unit)
    end subroutine read_io_counters

    subroutine parse_counter(line, value)
        character(*), intent(in) :: line
        integer(int64), intent(out) :: value
        integer :: separator, status
        value = -1_int64
        separator = index(line, ':')
        if (separator == 0 .or. separator == len_trim(line)) return
        read(line(separator + 1:), *, iostat=status) value
        if (status /= 0) value = -1_int64
    end subroutine parse_counter

    pure integer(int64) function counter_delta(before, after)
        integer(int64), intent(in) :: before, after
        if (before < 0_int64 .or. after < 0_int64 .or. after < before) then
            counter_delta = -1_int64
        else
            counter_delta = after - before
        end if
    end function counter_delta

    real(real64) function elapsed_seconds(start_count, clock_rate)
        integer(int64), intent(in) :: start_count, clock_rate
        integer(int64) :: finish_count
        call system_clock(finish_count)
        elapsed_seconds = real(finish_count - start_count, real64)/real(clock_rate, real64)
    end function elapsed_seconds

    subroutine heap_sort(columns, seconds, labels, values)
        integer(int32), intent(inout) :: columns(:), seconds(:), labels(:)
        real(real64), intent(inout) :: values(:)
        integer :: count, root, last, parent, child
        integer(int32) :: saved_column, saved_second, saved_label
        real(real64) :: saved_value
        count = size(labels)
        if (count <= 1) return
        root = count/2 + 1
        last = count
        do
            if (root > 1) then
                root = root - 1
                saved_column = columns(root)
                saved_second = seconds(root)
                saved_label = labels(root)
                saved_value = values(root)
            else
                saved_column = columns(last)
                saved_second = seconds(last)
                saved_label = labels(last)
                saved_value = values(last)
                columns(last) = columns(1)
                seconds(last) = seconds(1)
                labels(last) = labels(1)
                values(last) = values(1)
                last = last - 1
                if (last == 1) then
                    columns(1) = saved_column
                    seconds(1) = saved_second
                    labels(1) = saved_label
                    values(1) = saved_value
                    exit
                end if
            end if
            parent = root
            child = root + root
            do while (child <= last)
                if (child < last) then
                    if (labels(child) < labels(child + 1)) child = child + 1
                end if
                if (saved_label < labels(child)) then
                    columns(parent) = columns(child)
                    seconds(parent) = seconds(child)
                    labels(parent) = labels(child)
                    values(parent) = values(child)
                    parent = child
                    child = child + child
                else
                    exit
                end if
            end do
            columns(parent) = saved_column
            seconds(parent) = saved_second
            labels(parent) = saved_label
            values(parent) = saved_value
        end do
    end subroutine heap_sort


    subroutine write_sequential_file(path, payload, count, batch, unit, columns, seconds, labels, values, &
        & write_seconds, file_bytes)
        character(*), intent(in) :: path
        integer, intent(in) :: payload, count, batch
        integer, intent(out) :: unit
        integer(int32), intent(in) :: columns(:), seconds(:), labels(:)
        real(real64), intent(in) :: values(:)
        real(real64), intent(out) :: write_seconds
        integer(int64), intent(out) :: file_bytes
        integer :: status, first, last, index
        integer(int64) :: start_count, clock_rate
        character(256) :: message
        call system_clock(start_count, clock_rate)
        open(newunit=unit, file=path, status='replace', action='readwrite', form='unformatted', &
            iostat=status, iomsg=message)
        if (status /= 0) then
            write(error_unit, '(a,1x,i0,1x,a)') "write open failed", status, trim(message)
            error stop 1
        end if
        write(unit, iostat=status) 'MCP', 1
        if (status /= 0) error stop "fixture header write failed"
        if (batch == 1) then
            do index = 1, count
                if (payload == 12) then
                    write(unit, iostat=status) columns(index), seconds(index), labels(index)
                else
                    write(unit, iostat=status) columns(index), seconds(index), labels(index), values(index)
                end if
                if (status /= 0) error stop "fixture record write failed"
            end do
        else
            first = 1
            do while (first <= count)
                last = min(count, first + batch - 1)
                if (payload == 12) then
                    write(unit, iostat=status) columns(first:last), seconds(first:last), labels(first:last)
                else
                    write(unit, iostat=status) columns(first:last), seconds(first:last), labels(first:last), &
                        values(first:last)
                end if
                if (status /= 0) error stop "fixture batch write failed"
                first = last + 1
            end do
        end if
        inquire(unit=unit, size=file_bytes, iostat=status)
        if (status /= 0) error stop "fixture size query failed"
        flush(unit, iostat=status)
        if (status /= 0) error stop "fixture flush failed"
        write_seconds = elapsed_seconds(start_count, clock_rate)
    end subroutine write_sequential_file

    subroutine read_sequential_file(unit, payload, count, batch, columns, seconds, labels, values, &
        & read_seconds, iostat)
        integer, intent(in) :: unit
        integer, intent(in) :: payload, count, batch
        integer(int32), intent(out) :: columns(:), seconds(:), labels(:)
        real(real64), intent(out) :: values(:)
        real(real64), intent(out) :: read_seconds
        integer, intent(out) :: iostat
        integer :: status, first, last
        character(3) :: signature
        integer :: block
        integer(int64) :: start_count, clock_rate
        call system_clock(start_count, clock_rate)
        values = 0.0_real64
        rewind(unit, iostat=status)
        if (status /= 0) then
            iostat = status
            read_seconds = 0.0_real64
            return
        end if
        read(unit, iostat=status) signature, block
        if (status /= 0 .or. signature /= 'MCP' .or. block /= 1) then
            iostat = merge(status, -1, status /= 0)
            close(unit)
            read_seconds = elapsed_seconds(start_count, clock_rate)
            return
        end if
        if (batch == 1) then
            do first = 1, count
                if (payload == 12) then
                    read(unit, iostat=status) columns(first), seconds(first), labels(first)
                else
                    read(unit, iostat=status) columns(first), seconds(first), labels(first), values(first)
                end if
                if (status /= 0) then
                    iostat = status
                    close(unit)
                    read_seconds = elapsed_seconds(start_count, clock_rate)
                    return
                end if
            end do
        else
            first = 1
            do while (first <= count)
                last = min(count, first + batch - 1)
                if (payload == 12) then
                    read(unit, iostat=status) columns(first:last), seconds(first:last), labels(first:last)
                else
                    read(unit, iostat=status) columns(first:last), seconds(first:last), labels(first:last), &
                        values(first:last)
                end if
                if (status /= 0) then
                    iostat = status
                    close(unit)
                    read_seconds = elapsed_seconds(start_count, clock_rate)
                    return
                end if
                first = last + 1
            end do
        end if
        close(unit, status='delete', iostat=status)
        iostat = status
        read_seconds = elapsed_seconds(start_count, clock_rate)
    end subroutine read_sequential_file


    subroutine snapshot_io(rchar, wchar, syscr, syscw, read_bytes, write_bytes)
        integer(int64), intent(out) :: rchar, wchar, syscr, syscw, read_bytes, write_bytes
        call read_io_counters(rchar, wchar, syscr, syscw, read_bytes, write_bytes)
    end subroutine snapshot_io

    subroutine run_construct(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer(int64) :: start_count, clock_rate
        logical :: valid
        call system_clock(start_count, clock_rate)
        call generate_sequence(opt%count, opt%seed, opt%payload, columns, seconds, labels, values)
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
        call emit_int64("payload_bytes", int(opt%count, int64)*int(opt%payload, int64))
        call emit_real("construct_seconds", elapsed_seconds(start_count, clock_rate))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call verify_sequence(columns, seconds, labels, values, opt%payload, opt%seed, 30, valid)
        call emit_logical("verified", valid)
        verified = valid
    end subroutine run_construct

    subroutine run_sort_only(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer(int64) :: start_count, clock_rate, sort_count
        integer :: index
        logical :: valid
        call system_clock(start_count, clock_rate)
        call generate_sequence(opt%count, opt%seed, opt%payload, columns, seconds, labels, values)
        call emit_real("construct_seconds", elapsed_seconds(start_count, clock_rate))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call system_clock(sort_count)
        call heap_sort(columns, seconds, labels, values)
        call emit_real("sort_seconds", elapsed_seconds(sort_count, clock_rate))
        valid = .true.
        do index = 2, opt%count
            if (labels(index) < labels(index - 1)) valid = .false.
        end do
        call emit_hex("sorted_checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call emit_logical("sort_order_valid", valid)
        verified = valid
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
    end subroutine run_sort_only

    subroutine run_write_read(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer(int64) :: start_count, clock_rate, file_bytes, before(6), after(6)
        real(real64) :: construct_seconds, write_seconds, read_seconds
        integer :: status, unit
        logical :: valid
        call system_clock(start_count, clock_rate)
        call generate_sequence(opt%count, opt%seed, opt%payload, columns, seconds, labels, values)
        construct_seconds = elapsed_seconds(start_count, clock_rate)
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        call write_sequential_file(opt%path, opt%payload, opt%count, opt%batch, unit, &
            columns, seconds, labels, values, write_seconds, file_bytes)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        call emit_int64("write_rchar", counter_delta(before(1), after(1)))
        call emit_int64("write_wchar", counter_delta(before(2), after(2)))
        call emit_int64("write_syscr", counter_delta(before(3), after(3)))
        call emit_int64("write_syscw", counter_delta(before(4), after(4)))
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        columns = 0
        seconds = 0
        labels = 0
        values = 0.0_real64
        call read_sequential_file(unit, opt%payload, opt%count, opt%batch, &
            columns, seconds, labels, values, read_seconds, status)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        if (status /= 0) error stop "fixture read failed"
        call verify_sequence(columns, seconds, labels, values, opt%payload, opt%seed, 30, valid)
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
        call emit_int("batch", opt%batch)
        call emit_int64("file_bytes", file_bytes)
        call emit_real("construct_seconds", construct_seconds)
        call emit_real("write_seconds", write_seconds)
        call emit_real("read_seconds", read_seconds)
        call emit_int64("read_rchar", counter_delta(before(1), after(1)))
        call emit_int64("read_wchar", counter_delta(before(2), after(2)))
        call emit_int64("read_syscr", counter_delta(before(3), after(3)))
        call emit_int64("read_syscw", counter_delta(before(4), after(4)))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call emit_logical("verified", valid)
        verified = valid
    end subroutine run_write_read

    subroutine run_full(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer(int64) :: start_count, clock_rate, sort_count, file_bytes, before(6), after(6)
        real(real64) :: construct_seconds, write_seconds, read_seconds, sort_seconds
        integer :: status, index, unit
        logical :: valid
        call system_clock(start_count, clock_rate)
        call generate_sequence(opt%count, opt%seed, opt%payload, columns, seconds, labels, values)
        construct_seconds = elapsed_seconds(start_count, clock_rate)
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        call write_sequential_file(opt%path, opt%payload, opt%count, opt%batch, unit, &
            columns, seconds, labels, values, write_seconds, file_bytes)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        call emit_int64("write_wchar", counter_delta(before(2), after(2)))
        call emit_int64("write_syscw", counter_delta(before(4), after(4)))
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        columns = 0
        seconds = 0
        labels = 0
        values = 0.0_real64
        call read_sequential_file(unit, opt%payload, opt%count, opt%batch, &
            columns, seconds, labels, values, read_seconds, status)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        if (status /= 0) error stop "fixture full read failed"
        call verify_sequence(columns, seconds, labels, values, opt%payload, opt%seed, 30, valid)
        call emit_int64("read_rchar", counter_delta(before(1), after(1)))
        call emit_int64("read_syscr", counter_delta(before(3), after(3)))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call system_clock(sort_count)
        call heap_sort(columns, seconds, labels, values)
        sort_seconds = elapsed_seconds(sort_count, clock_rate)
        do index = 2, opt%count
            if (labels(index) < labels(index - 1)) valid = .false.
        end do
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
        call emit_int("batch", opt%batch)
        call emit_int64("file_bytes", file_bytes)
        call emit_real("construct_seconds", construct_seconds)
        call emit_real("write_seconds", write_seconds)
        call emit_real("read_seconds", read_seconds)
        call emit_real("sort_seconds", sort_seconds)
        call emit_real("total_seconds", elapsed_seconds(start_count, clock_rate))
        call emit_hex("sorted_checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call emit_logical("sort_order_valid", valid)
        call emit_logical("verified", valid)
        verified = valid
    end subroutine run_full

    subroutine parse_channels(spec, channels, counts, channel_count)
        character(*), intent(in) :: spec
        integer, allocatable, intent(out) :: channels(:), counts(:)
        integer, intent(out) :: channel_count
        integer :: token_start, comma, colon, status, capacity, channel_number
        character(len=128) :: token
        channel_count = 0
        capacity = 8
        allocate(channels(capacity), counts(capacity))
        token_start = 1
        do while (token_start <= len_trim(spec))
            comma = index(spec(token_start:), ',')
            if (comma == 0) then
                token = adjustl(spec(token_start:))
                token_start = len_trim(spec) + 1
            else
                token = adjustl(spec(token_start:token_start + comma - 2))
                token_start = token_start + comma
            end if
            colon = index(token, ':')
            if (colon == 0) error stop "channel specification requires CHANNEL:COUNT"
            read(token(:colon - 1), *, iostat=status) channel_number
            if (status /= 0 .or. channel_number < 30) error stop "invalid channel number"
            if (channel_count == capacity) then
                block
                    integer, allocatable :: grown_channels(:), grown_counts(:)
                    allocate(grown_channels(2*capacity), grown_counts(2*capacity))
                    grown_channels(:channel_count) = channels
                    grown_counts(:channel_count) = counts
                    call move_alloc(grown_channels, channels)
                    call move_alloc(grown_counts, counts)
                    capacity = 2*capacity
                end block
            end if
            channel_count = channel_count + 1
            channels(channel_count) = channel_number
            read(token(colon + 1:), *, iostat=status) counts(channel_count)
            if (status /= 0 .or. counts(channel_count) < 0) error stop "invalid channel count"
        end do
    end subroutine parse_channels

    subroutine run_interleaved(opt)
        type(options), intent(in) :: opt
        integer, allocatable :: channels(:), counts(:), units(:)
        integer :: channel_count, index, position, channel, total_records, max_count
        integer :: status, payload
        character(len=600) :: filename
        integer(int32) :: column, second, label, expected_column, expected_second, expected_label
        real(real64) :: value, expected_value
        integer(int64) :: start_count, clock_rate, file_bytes, total_bytes, before(6), after(6)
        real(real64) :: write_seconds, read_seconds
        logical :: valid
        call parse_channels(opt%channels, channels, counts, channel_count)
        if (channel_count == 0) error stop "channels are required"
        allocate(units(channel_count))
        total_records = sum(counts)
        max_count = maxval(counts)
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        call system_clock(start_count, clock_rate)
        do index = 1, channel_count
            write(filename, '(a,a,i0)') trim(opt%path), ".ch", channels(index)
            open(newunit=units(index), file=trim(filename), status='replace', action='readwrite', &
                form='unformatted', iostat=status)
            if (status /= 0) error stop "fixture channel open failed"
            write(units(index), iostat=status) 'MCP', 1
            if (status /= 0) error stop "fixture channel header failed"
        end do
        do position = 1, max_count
            do index = 1, channel_count
                channel = channels(index)
                if (position > counts(index)) cycle
                call fill_record(channel, position, opt%seed, column, second, label, value)
                if (channel == 30) then
                    write(units(index), iostat=status) column, second, label
                else
                    write(units(index), iostat=status) column, second, label, value
                end if
                if (status /= 0) error stop "fixture interleaved write failed"
            end do
        end do
        total_bytes = 0_int64
        do index = 1, channel_count
            inquire(unit=units(index), size=file_bytes, iostat=status)
            if (status /= 0) error stop "fixture interleaved size query failed"
            total_bytes = total_bytes + file_bytes
            flush(units(index), iostat=status)
            if (status /= 0) error stop "fixture interleaved flush failed"
        end do
        write_seconds = elapsed_seconds(start_count, clock_rate)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        call emit_int64("write_wchar", counter_delta(before(2), after(2)))
        call emit_int64("write_syscw", counter_delta(before(4), after(4)))
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        call system_clock(start_count, clock_rate)
        valid = .true.
        do index = 1, channel_count
            channel = channels(index)
            rewind(units(index), iostat=status)
            if (status /= 0) error stop "fixture interleaved rewind failed"
            block
                character(3) :: signature
                integer :: block_number
                read(units(index), iostat=status) signature, block_number
                if (status /= 0 .or. signature /= 'MCP' .or. block_number /= 1) then
                    valid = .false.
                    close(units(index), status='delete')
                    cycle
                end if
            end block
            payload = merge(12, 20, channel == 30)
            do position = 1, counts(index)
                if (payload == 12) then
                    read(units(index), iostat=status) column, second, label
                else
                    read(units(index), iostat=status) column, second, label, value
                end if
                if (status /= 0) then
                    valid = .false.
                    exit
                end if
                call fill_record(channel, position, opt%seed, expected_column, expected_second, &
                    expected_label, expected_value)
                if (column /= expected_column .or. second /= expected_second .or. label /= expected_label) &
                    valid = .false.
                if (payload == 20) then
                    if (transfer(value, 0_int64) /= transfer(expected_value, 0_int64)) valid = .false.
                end if
                if (.not. valid) exit
            end do
            close(units(index), status='delete', iostat=status)
            if (status /= 0 .and. channel /= 30) valid = .false.
        end do
        read_seconds = elapsed_seconds(start_count, clock_rate)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        call emit_int("channels", channel_count)
        call emit_int("records", total_records)
        call emit_int64("file_bytes", total_bytes)
        call emit_real("write_seconds", write_seconds)
        call emit_real("read_seconds", read_seconds)
        call emit_int64("read_rchar", counter_delta(before(1), after(1)))
        call emit_int64("read_syscr", counter_delta(before(3), after(3)))
        call emit_logical("verified", valid)
        verified = valid
    end subroutine run_interleaved

    subroutine write_same_file(path, payload, count, columns, seconds, labels, values, file_bytes)
        character(*), intent(in) :: path
        integer, intent(in) :: payload, count
        integer(int32), intent(in) :: columns(:), seconds(:), labels(:)
        real(real64), intent(in) :: values(:)
        integer(int64), intent(out) :: file_bytes
        integer :: unit, status, index
        open(newunit=unit, file=path, status='replace', action='readwrite', form='unformatted', &
            iostat=status)
        if (status /= 0) error stop "same-file open failed"
        write(unit) 'MCP', 1
        do index = 1, count
            if (payload == 12) then
                write(unit) columns(index), seconds(index), labels(index)
            else
                write(unit) columns(index), seconds(index), labels(index), values(index)
            end if
        end do
        inquire(unit=unit, size=file_bytes)
        close(unit, iostat=status)
        if (status /= 0) error stop "same-file close failed"
    end subroutine write_same_file

    subroutine run_same_write(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer(int64) :: file_bytes, start_count, clock_rate
        call generate_sequence(opt%count, opt%seed, opt%payload, columns, seconds, labels, values)
        call system_clock(start_count, clock_rate)
        call write_same_file(opt%path, opt%payload, opt%count, columns, seconds, labels, values, &
            file_bytes)
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
        call emit_int64("file_bytes", file_bytes)
        call emit_real("write_seconds", elapsed_seconds(start_count, clock_rate))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        verified = .true.
        call emit_logical("verified", verified)
    end subroutine run_same_write

    subroutine run_same_sequential(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer :: unit, status, index
        character(3) :: signature
        integer :: block
        integer(int64) :: start_count, clock_rate, before(6), after(6), file_bytes
        real(real64) :: read_seconds
        logical :: valid
        allocate(columns(opt%count), seconds(opt%count), labels(opt%count), values(opt%count))
        columns = 0; seconds = 0; labels = 0; values = 0.0_real64
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        call system_clock(start_count, clock_rate)
        open(newunit=unit, file=opt%path, status='old', action='read', form='unformatted', iostat=status)
        if (status /= 0) error stop "same-sequential open failed"
        read(unit, iostat=status) signature, block
        if (status /= 0 .or. signature /= 'MCP' .or. block /= 1) error stop "same-sequential header failed"
        do index = 1, opt%count
            if (opt%payload == 12) then
                read(unit, iostat=status) columns(index), seconds(index), labels(index)
            else
                read(unit, iostat=status) columns(index), seconds(index), labels(index), values(index)
            end if
            if (status /= 0) error stop "same-sequential record read failed"
        end do
        inquire(unit=unit, size=file_bytes)
        close(unit, iostat=status)
        if (status /= 0) error stop "same-sequential close failed"
        read_seconds = elapsed_seconds(start_count, clock_rate)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        call verify_sequence(columns, seconds, labels, values, opt%payload, opt%seed, 30, valid)
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
        call emit_int64("file_bytes", file_bytes)
        call emit_real("read_seconds", read_seconds)
        call emit_int64("read_rchar", counter_delta(before(1), after(1)))
        call emit_int64("read_syscr", counter_delta(before(3), after(3)))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call emit_logical("verified", valid)
        verified = valid
    end subroutine run_same_sequential

    subroutine run_same_stream(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer :: unit, status, index, marker_count
        integer(int32) :: leading_marker, trailing_marker
        character(3) :: signature
        integer :: block
        integer(int64) :: start_count, clock_rate, before(6), after(6), file_bytes
        real(real64) :: read_seconds
        logical :: valid
        allocate(columns(opt%count), seconds(opt%count), labels(opt%count), values(opt%count))
        columns = 0; seconds = 0; labels = 0; values = 0.0_real64
        marker_count = 0
        call snapshot_io(before(1), before(2), before(3), before(4), before(5), before(6))
        call system_clock(start_count, clock_rate)
        open(newunit=unit, file=opt%path, status='old', action='read', form='unformatted', &
            access='stream', iostat=status)
        if (status /= 0) error stop "same-stream open failed"
        ! Sequential unformatted records use two 32-bit length markers around each payload.
        read(unit, iostat=status) leading_marker
        if (status /= 0 .or. leading_marker /= 7) error stop "same-stream header leading marker"
        read(unit, iostat=status) signature, block
        if (status /= 0 .or. signature /= 'MCP' .or. block /= 1) error stop "same-stream header payload"
        read(unit, iostat=status) trailing_marker
        if (status /= 0 .or. trailing_marker /= leading_marker) error stop "same-stream header trailing marker"
        marker_count = marker_count + 2
        do index = 1, opt%count
            read(unit, iostat=status) leading_marker
            if (status /= 0 .or. leading_marker /= opt%payload) error stop "same-stream record leading marker"
            if (opt%payload == 12) then
                read(unit, iostat=status) columns(index), seconds(index), labels(index)
            else
                read(unit, iostat=status) columns(index), seconds(index), labels(index), values(index)
            end if
            if (status /= 0) error stop "same-stream record payload"
            read(unit, iostat=status) trailing_marker
            if (status /= 0 .or. trailing_marker /= leading_marker) error stop "same-stream record trailing marker"
            marker_count = marker_count + 2
        end do
        inquire(unit=unit, size=file_bytes)
        close(unit, iostat=status)
        if (status /= 0) error stop "same-stream close failed"
        read_seconds = elapsed_seconds(start_count, clock_rate)
        call snapshot_io(after(1), after(2), after(3), after(4), after(5), after(6))
        call verify_sequence(columns, seconds, labels, values, opt%payload, opt%seed, 30, valid)
        call emit_int("payload", opt%payload)
        call emit_int("records", opt%count)
        call emit_int("markers_checked", marker_count)
        call emit_int64("file_bytes", file_bytes)
        call emit_real("read_seconds", read_seconds)
        call emit_int64("read_rchar", counter_delta(before(1), after(1)))
        call emit_int64("read_syscr", counter_delta(before(3), after(3)))
        call emit_hex("checksum", sequence_checksum(columns, seconds, labels, values, opt%payload))
        call emit_logical("verified", valid)
        verified = valid
    end subroutine run_same_stream

    subroutine run_short_read(opt)
        type(options), intent(in) :: opt
        integer(int32), allocatable :: columns(:), seconds(:), labels(:)
        real(real64), allocatable :: values(:)
        integer :: unit, status, index, records_read
        character(3) :: signature
        integer :: block
        allocate(columns(max(1, opt%count)), seconds(max(1, opt%count)), labels(max(1, opt%count)), &
            values(max(1, opt%count)))
        records_read = 0
        open(newunit=unit, file=opt%path, status='old', action='read', form='unformatted', iostat=status)
        if (status /= 0) error stop "short-read open failed"
        read(unit, iostat=status) signature, block
        if (status /= 0) error stop "short-read header failed"
        do index = 1, opt%count
            if (opt%payload == 12) then
                read(unit, iostat=status) columns(index), seconds(index), labels(index)
            else
                read(unit, iostat=status) columns(index), seconds(index), labels(index), values(index)
            end if
            if (status /= 0) exit
            records_read = records_read + 1
        end do
        close(unit)
        call emit_int("records_read", records_read)
        call emit_int("read_iostat", status)
        call emit_logical("short_read_detected", status /= 0)
        verified = status /= 0
        if (.not. verified) error stop "short-read pattern was not detected"
    end subroutine run_short_read

    subroutine run_close_failure(opt)
        type(options), intent(in) :: opt
        integer :: unit, status
        character(256) :: message
        open(newunit=unit, file=opt%path, status='old', action='read', form='unformatted', iostat=status)
        if (status /= 0) error stop "close-failure open failed"
        close(unit, status='delete', iostat=status, iomsg=message)
        call emit_int("close_iostat", status)
        call emit_logical("close_failure_detected", status /= 0)
        verified = status /= 0
        if (.not. verified) error stop "close-delete failure was not detected"
    end subroutine run_close_failure

end program angular_io_fixture
