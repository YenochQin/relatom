! Probe for the version 1 CSF--ANG layout, fixtures, and streaming reads.
program angular_sparse_storage_probe
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64, error_unit
    use angular_sparse_storage, only: angular_sparse_header, angular_sparse_block, &
        angular_sparse_file, angular_sparse_order_state, sparse_header_bytes, &
        sparse_block_entry_bytes, sparse_footer_bytes, sparse_segment_count, &
        sparse_segment_length, sparse_segment_start, sparse_is_diagonal_position, &
        sparse_position_column, write_angular_sparse_file, read_angular_sparse_file, &
        open_angular_sparse_file, close_angular_sparse_file, read_angular_sparse_sparse, &
        read_angular_sparse_directory, read_angular_sparse_segment, reset_sparse_order_state
    implicit none (type, external)

    integer :: argument_count
    character(len=512) :: mode, path

    argument_count = command_argument_count()
    if (argument_count == 0) then
        write(error_unit, '(a)') "angular_sparse_storage probe requires a mode"
        error stop 1
    end if
    call get_command_argument(1, mode)
    select case (trim(mode))
    case ("--write-fixtures")
        if (argument_count /= 2) error stop "usage: probe --write-fixtures DIR"
        call get_command_argument(2, path)
        call write_all_fixtures(trim(path))
    case ("--write-boundary")
        if (argument_count /= 2) error stop "usage: probe --write-boundary DIR"
        call get_command_argument(2, path)
        call check_wide_counts()
        call write_boundary_fixtures(trim(path))
    case ("--verify")
        if (argument_count /= 2) error stop "usage: probe --verify FILE"
        call get_command_argument(2, path)
        call verify_file(trim(path), .true., .true.)
    case ("--verify-strict")
        if (argument_count /= 2) error stop "usage: probe --verify-strict FILE"
        call get_command_argument(2, path)
        call verify_file(trim(path), .true., .false.)
    case ("--verify-metadata")
        if (argument_count /= 2) error stop "usage: probe --verify-metadata FILE"
        call get_command_argument(2, path)
        call verify_file(trim(path), .false., .false.)
    case ("--verify-last")
        call get_command_argument(2,path)
        call verify_last(trim(path))
    case ("--verify-stream")
        if (argument_count /= 2) error stop "usage: probe --verify-stream FILE"
        call get_command_argument(2, path)
        call verify_stream(trim(path))
    case ("--sizes")
        call print_sizes()
    case default
        error stop "unknown probe mode"
    end select

contains

    subroutine verify_last(path)
        use angular_reader, only: angular_dataset
        character(*), intent(in) :: path
        type(angular_dataset) :: dataset
        integer :: position(1)
        real(real64) :: coefficient(1)
        integer(int64) :: total

        call dataset%open(path,0,1,1)
        call dataset%select_block(1)
        total = dataset%current%contribution_count
        if (dataset%current%group_offsets(2) /= total) error stop "wide directory"
        call dataset%read_values(total-1,position,coefficient)
        if (position(1) /= 2 .or. coefficient(1) /= -1.5_real64) error stop "wide last contribution"
        call dataset%close()
    end subroutine

    subroutine check_wide_counts()
        type(angular_sparse_header) :: header
        type(angular_sparse_block) :: block
        integer(int64), parameter :: boundary = 2_int64**32

        header%segment_capacity = 65536
        block%data_offset = 512
        block%contribution_count = boundary + 1
        if (sparse_segment_count(1, boundary+1) /= boundary+1) error stop "wide segment count"
        if (sparse_segment_count(65536, boundary) /= 65536) error stop "exact segment count"
        if (sparse_segment_start(header,block,65536_int64) /= 512+12*boundary) error stop "wide last offset"
        if (sparse_segment_start(header,block,65537_int64) /= -1) error stop "past final segment"
        if (sparse_segment_length(huge(boundary)) /= -1) error stop "segment length overflow"
    end subroutine

    subroutine write_all_fixtures(directory)
        character(*), intent(in) :: directory
        type(angular_sparse_header) :: h
        type(angular_sparse_block) :: block

        ! Layout-only fixtures from Plan 0023-1 section 5.2.
        call base_header(h, 1, 2, 1_int64, 0, 0, 65536)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 1_int64
        block%cutoff = 0_int64
        block%local_columns = 0_int64
        block%sparse_positions = 0_int64
        block%group_count = 0_int64
        block%contribution_count = 0_int64
        block%column_ends = [0_int32]
        allocate(block%row_indices(0), block%labels(0), block%positions(0), block%coefficients(0))
        block%channel_offsets = [0_int64, 0_int64, 0_int64]
        block%group_offsets = [0_int64]
        call write_one(directory, "empty_partition", h, block)

        call base_header(h, 0, 1, 1_int64, 0, 0, 65536)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 1_int64
        block%cutoff = 0_int64
        block%local_columns = 1_int64
        block%sparse_positions = 1_int64
        block%group_count = 1_int64
        block%contribution_count = 1_int64
        block%column_ends = [0_int32, 1_int32]
        block%row_indices = [1_int32]
        block%channel_offsets = [0_int64, 1_int64, 1_int64]
        block%group_offsets = [0_int64, 1_int64]
        block%labels = [217_int32]
        block%positions = [1_int32]
        block%coefficients = [1.0_real64]
        call write_one(directory, "single_diagonal_t_layout", h, block)

        call base_header(h, 1, 2, 1_int64, 1, 0, 65536)
        block = angular_sparse_block()
        block%two_j = 2
        block%parity = -1
        block%csf_count = 1_int64
        block%cutoff = 0_int64
        block%local_columns = 0_int64
        block%sparse_positions = 0_int64
        block%group_count = 0_int64
        block%contribution_count = 0_int64
        block%column_ends = [0_int32]
        allocate(block%row_indices(0), block%labels(0), block%positions(0), block%coefficients(0))
        block%channel_offsets = [0_int64, 0_int64, 0_int64, 0_int64]
        block%group_offsets = [0_int64]
        call write_one(directory, "rank_without_columns", h, block)

        call base_header(h, 0, 1, 1_int64, 1, 0, 65536)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 1_int64
        block%cutoff = 0_int64
        block%local_columns = 1_int64
        block%sparse_positions = 1_int64
        block%group_count = 0_int64
        block%contribution_count = 0_int64
        block%column_ends = [0_int32, 1_int32]
        block%row_indices = [1_int32]
        block%channel_offsets = [0_int64, 0_int64, 0_int64, 0_int64]
        block%group_offsets = [0_int64]
        allocate(block%labels(0), block%positions(0), block%coefficients(0))
        call write_one(directory, "no_contributions", h, block)

        call base_header(h, 0, 1, 2_int64, 1, 0, 65536)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 2_int64
        block%cutoff = 0_int64
        block%local_columns = 2_int64
        block%sparse_positions = 3_int64
        block%group_count = 1_int64
        block%contribution_count = 1_int64
        block%column_ends = [0_int32, 1_int32, 3_int32]
        block%row_indices = [1_int32, 1_int32, 2_int32]
        block%channel_offsets = [0_int64, 1_int64, 1_int64, 1_int64]
        block%group_offsets = [0_int64, 1_int64]
        block%labels = [217_int32]
        block%positions = [2_int32]
        block%coefficients = [-1.5_real64]
        call write_one(directory, "off_diagonal_t", h, block)

        ! Canonical order, two segments, multiple groups, repeated positions, signed zero.
        call base_header(h, 0, 1, 3_int64, 1, 1, 2)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 3_int64
        block%cutoff = 0_int64
        block%local_columns = 3_int64
        block%sparse_positions = 6_int64
        block%group_count = 2_int64
        block%contribution_count = 5_int64
        block%column_ends = [0_int32, 1_int32, 3_int32, 6_int32]
        block%row_indices = [1_int32, 1_int32, 2_int32, 1_int32, 2_int32, 3_int32]
        block%channel_offsets = [0_int64, 2_int64, 2_int64, 2_int64]
        block%group_offsets = [0_int64, 3_int64, 5_int64]
        block%labels = [217_int32, 218_int32]
        block%positions = [2_int32, 2_int32, 4_int32, 4_int32, 4_int32]
        block%coefficients = [1.0_real64, -0.0_real64, -1.25_real64, 2.5_real64, -2.0_real64]
        call write_one(directory, "canonical_segments", h, block)

        ! Original order with non-monotonic positions inside a group combined by one group.
        call base_header(h, 0, 1, 3_int64, 1, 0, 2)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 3_int64
        block%cutoff = 0_int64
        block%local_columns = 3_int64
        block%sparse_positions = 6_int64
        block%group_count = 1_int64
        block%contribution_count = 3_int64
        block%column_ends = [0_int32, 1_int32, 3_int32, 6_int32]
        block%row_indices = [1_int32, 1_int32, 2_int32, 1_int32, 2_int32, 3_int32]
        block%channel_offsets = [0_int64, 1_int64, 1_int64, 1_int64]
        block%group_offsets = [0_int64, 3_int64]
        block%labels = [217_int32]
        block%positions = [5_int32, 2_int32, 4_int32]
        block%coefficients = [0.5_real64, -0.25_real64, 0.125_real64]
        call write_one(directory, "unsorted_original_order", h, block)

        ! Empty T channel, one V(0) group and one V(1) group at the same position.
        call base_header(h, 0, 1, 2_int64, 1, 0, 65536)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 2_int64
        block%cutoff = 0_int64
        block%local_columns = 2_int64
        block%sparse_positions = 3_int64
        block%group_count = 2_int64
        block%contribution_count = 2_int64
        block%column_ends = [0_int32, 1_int32, 3_int32]
        block%row_indices = [1_int32, 1_int32, 2_int32]
        block%channel_offsets = [0_int64, 0_int64, 1_int64, 2_int64]
        block%group_offsets = [0_int64, 1_int64, 2_int64]
        block%labels = [10031043_int32, 10031043_int32]
        block%positions = [2_int32, 2_int32]
        block%coefficients = [0.5_real64, -0.25_real64]
        call write_one(directory, "mixed_channels", h, block)
    end subroutine write_all_fixtures

    subroutine write_boundary_fixtures(directory)
        character(*), intent(in) :: directory
        integer :: index
        integer(int64), parameter :: capacity_one_counts(4) = [0_int64, 1_int64, 2_int64, 3_int64]
        integer(int64), parameter :: capacity_three_counts(7) = [0_int64, 2_int64, 3_int64, 4_int64, &
            5_int64, 6_int64, 7_int64]
        integer(int64), parameter :: capacity_max_counts(7) = [0_int64, 65535_int64, 65536_int64, &
            65537_int64, 131071_int64, 131072_int64, 131073_int64]

        do index = 1, size(capacity_one_counts)
            call write_boundary(directory, 1, capacity_one_counts(index))
        end do
        do index = 1, size(capacity_three_counts)
            call write_boundary(directory, 3, capacity_three_counts(index))
        end do
        do index = 1, size(capacity_max_counts)
            call write_boundary(directory, 65536, capacity_max_counts(index))
        end do
    end subroutine write_boundary_fixtures

    subroutine write_boundary(directory, capacity, contribution_count)
        character(*), intent(in) :: directory
        integer, intent(in) :: capacity
        integer(int64), intent(in) :: contribution_count
        type(angular_sparse_header) :: h
        type(angular_sparse_block) :: block
        integer(int64) :: index
        integer :: i

        call base_header(h, 0, 1, 2_int64, 1, 0, capacity)
        block = angular_sparse_block()
        block%two_j = 0
        block%parity = 1
        block%csf_count = 2_int64
        block%cutoff = 0_int64
        block%local_columns = 2_int64
        block%sparse_positions = 3_int64
        block%column_ends = [0_int32, 1_int32, 3_int32]
        block%row_indices = [1_int32, 1_int32, 2_int32]
        if (contribution_count == 0_int64) then
            block%group_count = 0_int64
            block%contribution_count = 0_int64
            block%channel_offsets = [0_int64, 0_int64, 0_int64, 0_int64]
            block%group_offsets = [0_int64]
            allocate(block%labels(0), block%positions(0), block%coefficients(0))
        else
            block%group_count = 1_int64
            block%contribution_count = contribution_count
            block%channel_offsets = [0_int64, 1_int64, 1_int64, 1_int64]
            block%group_offsets = [0_int64, contribution_count]
            block%labels = [217_int32]
            allocate(block%positions(int(contribution_count)))
            allocate(block%coefficients(int(contribution_count)))
            do i = 1, int(contribution_count)
                block%positions(i) = 2_int32
                if (i == 3) then
                    block%coefficients(i) = -0.0_real64
                else
                    block%coefficients(i) = real(mod(i, 17) - 8, real64) * 0.125_real64
                end if
            end do
        end if
        index = contribution_count
        call write_one_named(directory, "boundary-c"//trim(itoa(int(capacity)))//"-n"//trim(itoa64(index)), &
            h, block)
    end subroutine write_boundary

    subroutine base_header(h, rank, rank_count, csf_count, max_rank, order_kind, capacity)
        type(angular_sparse_header), intent(out) :: h
        integer, intent(in) :: rank, rank_count, max_rank, order_kind, capacity
        integer(int64), intent(in) :: csf_count
        integer :: index
        h = angular_sparse_header()
        h%rank = rank
        h%rank_count = rank_count
        h%csf_count = csf_count
        h%max_multipole_rank = max_rank
        h%order_kind = order_kind
        h%segment_capacity = capacity
        h%generation = 42_int64
        h%block_count = 1_int64
        h%orbital_radix = 215
        h%orbital_count = 16_int64
        h%electron_count = 2_int64
        h%core_subshell_count = 1_int64
        h%interaction_flags = 0
        h%angular_convention = 1
        h%cutoff = 1.0e-10_real64
        do index = 1, 32
            h%basis_sha256(index) = int(index, int8)
        end do
    end subroutine base_header

    subroutine write_one(directory, name, h, block)
        character(*), intent(in) :: directory, name
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(in) :: block
        call write_one_named(directory, name, h, block)
    end subroutine write_one

    subroutine write_one_named(directory, name, h, block)
        character(*), intent(in) :: directory, name
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(in) :: block
        integer :: write_status, io_status
        integer(int64) :: file_size
        character(len=:), allocatable :: file_path
        character(len=512) :: message

        file_path = trim(directory)//"/"//trim(name)//".spin-angular"
        call write_angular_sparse_file(trim(file_path), h, [block], write_status, message, &
            allow_layout_fixture=.true.)
        if (write_status /= 0) then
            write(error_unit, '(a)') trim(name)//" write failed: "//trim(message)
            error stop 1
        end if
        inquire(file=trim(file_path), size=file_size, iostat=io_status)
        if (io_status /= 0) error stop "cannot query written fixture size"
        print '(a)', trim(name)//" "//trim(itoa64(file_size))
    end subroutine write_one_named

    subroutine verify_file(file_path, verify_payload, allow_layout)
        character(*), intent(in) :: file_path
        logical, intent(in) :: verify_payload, allow_layout
        type(angular_sparse_header) :: h
        type(angular_sparse_block), allocatable :: b(:)
        integer :: read_status
        character(len=512) :: message
        call read_angular_sparse_file(trim(file_path), h, b, read_status, message, &
            verify_payload=verify_payload, allow_layout_fixture=allow_layout)
        if (read_status /= 0) then
            write(error_unit, '(a)') "verify failed: "//trim(message)
            error stop 1
        end if
        if (verify_payload) then
            if (.not. allocated(b)) error stop "payload blocks not allocated"
            if (size(b) /= int(h%block_count)) error stop "block count mismatch"
        end if
        print '(a)', "ok "//trim(file_path)
    end subroutine verify_file

    subroutine verify_stream(file_path)
        character(*), intent(in) :: file_path
        type(angular_sparse_file) :: file
        type(angular_sparse_order_state) :: order_state
        integer(int32), allocatable :: column_ends(:), row_indices(:), positions(:), labels(:)
        real(real64), allocatable :: coefficients(:)
        integer(int64), allocatable :: channel_offsets(:), group_offsets(:)
        integer(int64) :: block_index, segment_count, segment_index, total, capacity, first_contribution, count
        integer :: status, block_count, segment_count_checked
        character(len=512) :: message
        type(angular_sparse_block) :: structure

        call open_angular_sparse_file(trim(file_path), file, status, message, allow_layout_fixture=.true.)
        if (status /= 0) then
            write(error_unit, '(a)') "stream open failed: "//trim(message)
            error stop 1
        end if
        block_count = size(file%blocks)
        total = 0_int64
        do block_index = 1_int64, int(block_count, int64)
            structure = file%blocks(int(block_index))
            call read_angular_sparse_sparse(file, block_index, column_ends, row_indices, status, message)
            if (status /= 0) call stream_failure(message)
            call read_angular_sparse_directory(file, block_index, channel_offsets, group_offsets, &
                labels, status, message)
            if (status /= 0) call stream_failure(message)
            call move_alloc(column_ends, structure%column_ends)
            call move_alloc(row_indices, structure%row_indices)
            call move_alloc(channel_offsets, structure%channel_offsets)
            call move_alloc(group_offsets, structure%group_offsets)
            call move_alloc(labels, structure%labels)
            call reset_sparse_order_state(order_state)
            segment_count = sparse_segment_count(file%header%segment_capacity, &
                structure%contribution_count)
            segment_count_checked = 0
            capacity = int(file%header%segment_capacity, int64)
            do segment_index = 0_int64, segment_count - 1_int64
                first_contribution = segment_index*capacity + 1_int64
                count = min(capacity, structure%contribution_count - first_contribution + 1_int64)
                if (sparse_segment_start(file%header, structure, segment_index) /= &
                    structure%data_offset + segment_index*sparse_segment_length(capacity)) &
                    error stop "segment start mismatch"
                if (sparse_segment_length(count) /= &
                    8_int64*count + iand(4_int64*count + 7_int64, not(7_int64))) &
                    error stop "segment length mismatch"
                call read_angular_sparse_segment(file, block_index, segment_index, positions, &
                    coefficients, status, message, order_state=order_state, structure=structure)
                if (status /= 0) call stream_failure(message)
                total = total + int(size(positions, kind=int64), int64)
                segment_count_checked = segment_count_checked + 1
                deallocate(positions, coefficients)
            end do
            if (segment_count_checked /= int(segment_count)) error stop "segment count mismatch"
            if (structure%local_columns > 0_int64) then
                if (sparse_position_column(structure, 1_int64) /= 1_int64) error stop "position column invalid"
                if (.not. sparse_is_diagonal_position(structure, int(structure%column_ends(2), int64))) &
                    error stop "diagonal position not detected"
            end if
            deallocate(structure%column_ends, structure%row_indices, structure%channel_offsets, &
                structure%group_offsets, structure%labels)
        end do
        call close_angular_sparse_file(file, status, message)
        if (status /= 0) call stream_failure(message)
        print '(a)', "ok-stream "//trim(file_path)//" "//trim(itoa64(total))
    end subroutine verify_stream

    subroutine stream_failure(message)
        character(*), intent(in) :: message
        write(error_unit, '(a)') "stream verification failed: "//trim(message)
        error stop 1
    end subroutine stream_failure

    subroutine print_sizes()
        integer :: header_size, entry_size, footer_size
        header_size = sparse_header_bytes
        entry_size = sparse_block_entry_bytes
        footer_size = sparse_footer_bytes
        print '(a,i0,a,i0,a,i0)', "header=", header_size, " entry=", entry_size, " footer=", footer_size
    end subroutine print_sizes

    pure function itoa(value) result(text)
        integer, intent(in) :: value
        character(len=32) :: text
        write(text, '(i0)') value
    end function itoa

    pure function itoa64(value) result(text)
        integer(int64), intent(in) :: value
        character(len=32) :: text
        write(text, '(i0)') value
    end function itoa64

end program angular_sparse_storage_probe
