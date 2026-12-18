! Version 1 CSF--ANG segmented angular sparse storage without content checksums.
module angular_sparse_storage
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)
    private

    public :: sparse_format_version, sparse_header_bytes, sparse_block_entry_bytes
    public :: sparse_footer_bytes, sparse_max_segment_capacity
    public :: sparse_magic, sparse_footer_magic, sparse_max_local_position
    public :: sparse_interaction_diagonal_only, sparse_interaction_first_order
    public :: angular_sparse_header, angular_sparse_block, angular_sparse_file
    public :: angular_sparse_order_state
    public :: write_angular_sparse_file, read_angular_sparse_file
    public :: open_angular_sparse_file, close_angular_sparse_file
    public :: read_angular_sparse_sparse, read_angular_sparse_directory
    public :: read_angular_sparse_segment, read_angular_sparse_block
    public :: sparse_segment_count, sparse_segment_length, sparse_segment_start
    public :: sparse_is_diagonal_position, sparse_position_column
    public :: build_header_bytes, build_block_entry_bytes, build_directory_bytes, build_segment_payload
    public :: put_i32, put_i64, validate_directory_arrays, validate_block_metadata, validate_header_metadata
    public :: reset_sparse_order_state

    integer, parameter :: sparse_format_version = 1
    integer, parameter :: sparse_header_bytes = 160
    integer, parameter :: sparse_block_entry_bytes = 88
    integer, parameter :: sparse_footer_bytes = 24
    integer, parameter :: sparse_max_segment_capacity = 65536
    integer, parameter :: sparse_interaction_diagonal_only = 1
    integer, parameter :: sparse_interaction_first_order = 2
    integer(int64), parameter :: sparse_max_local_position = 2147483646_int64
    integer(int32), parameter :: sparse_endian_marker = 16909060_int32
    character(len=*), parameter :: sparse_magic = "CSF--ANG"
    character(len=*), parameter :: sparse_footer_magic = "ANG-DONE"

    type :: angular_sparse_header
        integer(int32) :: version = sparse_format_version
        integer(int32) :: endian_marker = sparse_endian_marker
        integer(int32) :: header_size = sparse_header_bytes
        integer(int32) :: block_entry_size = sparse_block_entry_bytes
        integer(int32) :: segment_capacity = sparse_max_segment_capacity
        integer(int32) :: order_kind = 0
        integer(int32) :: rank = 0
        integer(int32) :: rank_count = 1
        integer(int32) :: orbital_radix = 215
        integer(int32) :: max_multipole_rank = 1
        integer(int64) :: generation = 0
        integer(int64) :: block_count = 0
        integer(int64) :: csf_count = 0
        integer(int64) :: orbital_count = 16
        integer(int64) :: electron_count = 2
        integer(int64) :: core_subshell_count = 0
        integer(int8) :: basis_sha256(32) = 0_int8
        integer(int64) :: block_table_start = sparse_header_bytes
        integer(int64) :: footer_start = 0
        real(real64) :: cutoff = 1.0e-10_real64
        integer(int32) :: interaction_flags = 0
        integer(int32) :: angular_convention = 1
    end type angular_sparse_header

    type :: angular_sparse_block
        integer(int32) :: two_j = 0
        integer(int32) :: parity = 1
        integer(int64) :: csf_count = 0
        integer(int64) :: cutoff = 0
        integer(int64) :: local_columns = 0
        integer(int64) :: sparse_positions = 0
        integer(int64) :: group_count = 0
        integer(int64) :: contribution_count = 0
        integer(int64) :: sparse_offset = 0
        integer(int64) :: directory_offset = 0
        integer(int64) :: data_offset = 0
        integer(int64) :: block_end = 0
        integer(int32), allocatable :: column_ends(:), row_indices(:)
        integer(int64), allocatable :: channel_offsets(:), group_offsets(:)
        integer(int32), allocatable :: labels(:), positions(:)
        real(real64), allocatable :: coefficients(:)
    end type angular_sparse_block

    type :: angular_sparse_file
        integer :: unit = -1
        type(angular_sparse_header) :: header
        type(angular_sparse_block), allocatable :: blocks(:)
        integer(int64) :: file_size = 0
        logical :: allow_layout_fixture = .false.
        logical :: layout_only = .false.
    end type angular_sparse_file

    type :: angular_sparse_order_state
        integer(int64) :: block_index = -1
        integer(int64) :: next_contribution = 1
        integer(int64) :: previous_group = 0
        integer(int64) :: previous_channel = 0
        integer(int64) :: previous_position = 0
        logical :: started = .false.
    end type angular_sparse_order_state

contains

    ! ---- checked nonnegative int64 arithmetic ----

    integer(int64) function checked_add(a, b) result(value)
        integer(int64), intent(in) :: a, b
        value = -1_int64
        if (a < 0_int64 .or. b < 0_int64) return
        if (a > huge(a) - b) return
        value = a + b
    end function checked_add

    integer(int64) function checked_mul(a, b) result(value)
        integer(int64), intent(in) :: a, b
        value = -1_int64
        if (a < 0_int64 .or. b < 0_int64) return
        if (a == 0_int64 .or. b == 0_int64) then
            value = 0_int64
            return
        end if
        if (a > huge(a) / b) return
        value = a * b
    end function checked_mul

    integer(int64) function checked_align8(value) result(aligned)
        integer(int64), intent(in) :: value
        aligned = -1_int64
        if (value < 0_int64 .or. value > huge(value) - 7_int64) return
        aligned = iand(value + 7_int64, not(7_int64))
    end function checked_align8

    ! ---- little-endian byte helpers ----

    pure function put_i32(value) result(bytes)
        integer(int32), intent(in) :: value
        character(len=4) :: bytes
        integer :: index
        do index = 1, 4
            bytes(index:index) = achar(int(iand(ishft(value, -8*(index-1)), 255_int32), int32))
        end do
    end function put_i32

    pure function put_i64(value) result(bytes)
        integer(int64), intent(in) :: value
        character(len=8) :: bytes
        integer :: index
        do index = 1, 8
            bytes(index:index) = achar(int(iand(ishft(value, -8*(index-1)), 255_int64), int32))
        end do
    end function put_i64

    pure function put_f64(value) result(bytes)
        real(real64), intent(in) :: value
        character(len=8) :: bytes
        bytes = put_i64(transfer(value, 0_int64))
    end function put_f64

    pure integer(int32) function get_i32(bytes, offset) result(value)
        character(*), intent(in) :: bytes
        integer, intent(in) :: offset
        integer :: index
        value = 0_int32
        do index = 4, 1, -1
            value = ior(ishft(value, 8), int(iachar(bytes(offset+index-1:offset+index-1)), int32))
        end do
    end function get_i32

    pure integer(int64) function get_i64(bytes, offset) result(value)
        character(*), intent(in) :: bytes
        integer, intent(in) :: offset
        integer :: index
        value = 0_int64
        do index = 8, 1, -1
            value = ior(ishft(value, 8), int(iachar(bytes(offset+index-1:offset+index-1)), int64))
        end do
    end function get_i64

    pure real(real64) function get_f64(bytes, offset) result(value)
        character(*), intent(in) :: bytes
        integer, intent(in) :: offset
        value = transfer(get_i64(bytes, offset), 0.0_real64)
    end function get_f64

    pure integer(int64) function align8(value) result(aligned)
        integer(int64), intent(in) :: value
        aligned = iand(value + 7_int64, not(7_int64))
    end function align8

    pure function zero_bytes(count) result(bytes)
        integer(int64), intent(in) :: count
        character(len=:), allocatable :: bytes
        if (count <= 0_int64) then
            allocate(character(len=0) :: bytes)
        else
            allocate(character(len=int(count)) :: bytes)
            bytes = repeat(achar(0), int(count))
        end if
    end function zero_bytes

    pure function i8_array_char(values) result(text)
        integer(int8), intent(in) :: values(:)
        character(len=size(values)) :: text
        integer :: index
        do index = 1, size(values)
            text(index:index) = achar(int(iand(int(values(index), int32), 255_int32), int32))
        end do
    end function i8_array_char

    pure function char_to_i8_array(text) result(values)
        character(*), intent(in) :: text
        integer(int8) :: values(len(text))
        integer :: index
        do index = 1, len(text)
            values(index) = transfer(text(index:index), 0_int8)
        end do
    end function char_to_i8_array

    pure logical function all_zero_chars(bytes) result(is_zero)
        character(*), intent(in) :: bytes
        integer :: index
        is_zero = .true.
        do index = 1, len(bytes)
            if (iachar(bytes(index:index)) /= 0) then
                is_zero = .false.
                return
            end if
        end do
    end function all_zero_chars

    ! ---- region lengths and segment arithmetic ----

    pure integer(int64) function sparse_segment_count(segment_capacity, contribution_count) result(count)
        integer(int32), intent(in) :: segment_capacity
        integer(int64), intent(in) :: contribution_count
        integer(int64) :: capacity
        count = -1_int64
        if (segment_capacity < 1 .or. segment_capacity > sparse_max_segment_capacity) return
        if (contribution_count < 0_int64) return
        if (contribution_count == 0_int64) then
            count = 0_int64
            return
        end if
        capacity = int(segment_capacity, int64)
        count = contribution_count / capacity
        if (mod(contribution_count, capacity) /= 0_int64) count = count + 1_int64
    end function sparse_segment_count

    integer(int64) function sparse_segment_length(count) result(length)
        integer(int64), intent(in) :: count
        logical :: ok
        if (count <= 0_int64) then
            length = 0_int64
            return
        end if
        ok = checked_segment_length(count, length)
        if (.not. ok) length = -1_int64
    end function sparse_segment_length

    logical function checked_segment_length(count, length)
        integer(int64), intent(in) :: count
        integer(int64), intent(out) :: length
        integer(int64) :: position_bytes, aligned_position_bytes, coefficient_bytes
        checked_segment_length = .false.
        length = 0_int64
        if (count <= 0_int64) then
            checked_segment_length = .true.
            return
        end if
        position_bytes = checked_mul(count, 4_int64)
        if (position_bytes < 0_int64) return
        aligned_position_bytes = checked_align8(position_bytes)
        if (aligned_position_bytes < 0_int64) return
        coefficient_bytes = checked_mul(count, 8_int64)
        if (coefficient_bytes < 0_int64) return
        length = checked_add(aligned_position_bytes, coefficient_bytes)
        if (length < 0_int64) return
        checked_segment_length = .true.
    end function checked_segment_length

    subroutine compute_block_sparse_length(block, length, ok)
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(out) :: length
        logical, intent(out) :: ok
        integer(int64) :: total_entries, byte_count
        ok = .false.
        length = 0_int64
        total_entries = checked_add(block%local_columns, 1_int64)
        if (total_entries < 0_int64) return
        total_entries = checked_add(total_entries, block%sparse_positions)
        if (total_entries < 0_int64) return
        byte_count = checked_mul(total_entries, 4_int64)
        if (byte_count < 0_int64) return
        length = checked_align8(byte_count)
        ok = length >= 0_int64
    end subroutine compute_block_sparse_length

    subroutine compute_block_directory_length(header, block, length, ok)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(out) :: length
        logical, intent(out) :: ok
        integer(int64) :: channels, terms, group_terms, label_terms, total
        ok = .false.
        length = 0_int64
        if (header%max_multipole_rank < 0 .or. block%group_count < 0_int64) return
        channels = checked_add(int(header%max_multipole_rank, int64), 2_int64)
        if (channels < 0_int64) return
        terms = checked_add(channels, 1_int64)
        if (terms < 0_int64) return
        terms = checked_mul(terms, 8_int64)
        if (terms < 0_int64) return
        group_terms = checked_add(block%group_count, 1_int64)
        if (group_terms < 0_int64) return
        group_terms = checked_mul(group_terms, 8_int64)
        if (group_terms < 0_int64) return
        label_terms = checked_mul(block%group_count, 4_int64)
        if (label_terms < 0_int64) return
        total = checked_add(terms, group_terms)
        if (total < 0_int64) return
        total = checked_add(total, label_terms)
        if (total < 0_int64) return
        length = checked_align8(total)
        ok = length >= 0_int64
    end subroutine compute_block_directory_length

    subroutine compute_block_data_length(header, block, length, ok)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(out) :: length
        logical, intent(out) :: ok
        integer(int64) :: capacity, full_segments, remainder, full_length, remainder_length, total
        ok = .false.
        length = 0_int64
        if (block%contribution_count < 0_int64) return
        capacity = int(header%segment_capacity, int64)
        if (capacity < 1_int64 .or. capacity > int(sparse_max_segment_capacity, int64)) return
        if (block%contribution_count == 0_int64) then
            ok = .true.
            return
        end if
        full_segments = block%contribution_count / capacity
        remainder = mod(block%contribution_count, capacity)
        if (.not. checked_segment_length(capacity, full_length)) return
        total = checked_mul(full_segments, full_length)
        if (total < 0_int64) return
        if (remainder > 0_int64) then
            if (.not. checked_segment_length(remainder, remainder_length)) return
        total = checked_add(total, remainder_length)
            if (total < 0_int64) return
        end if
        length = total
        ok = .true.
    end subroutine compute_block_data_length

    subroutine compute_segment_start(header, block, segment_index, offset, ok)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(in) :: segment_index
        integer(int64), intent(out) :: offset
        logical, intent(out) :: ok
        integer(int64) :: capacity, segment_count, full_length, product
        ok = .false.
        offset = 0_int64
        capacity = int(header%segment_capacity, int64)
        if (capacity < 1_int64 .or. capacity > int(sparse_max_segment_capacity, int64)) return
        segment_count = sparse_segment_count(header%segment_capacity, block%contribution_count)
        if (segment_index < 0_int64 .or. segment_index >= segment_count) return
        if (.not. checked_segment_length(capacity, full_length)) return
        product = checked_mul(segment_index, full_length)
        if (product < 0_int64) return
        offset = checked_add(block%data_offset, product)
        if (offset < 0_int64) return
        ok = .true.
    end subroutine compute_segment_start

    integer(int64) function sparse_segment_start(header, block, segment_index) result(offset)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(in) :: segment_index
        logical :: ok
        call compute_segment_start(header, block, segment_index, offset, ok)
        if (.not. ok) offset = -1_int64
    end function sparse_segment_start

    ! ---- sparse position helpers ----

    pure integer(int64) function sparse_position_column(block, position) result(column)
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(in) :: position
        integer(int64) :: low, high, middle
        column = 0_int64
        if (.not. allocated(block%column_ends)) return
        if (block%local_columns <= 0_int64) return
        if (position < 1_int64 .or. position > block%sparse_positions) return
        low = 1_int64
        high = block%local_columns
        do while (low < high)
            middle = low + (high - low) / 2_int64
            if (position <= int(block%column_ends(int(middle+1_int64)), int64)) then
                high = middle
            else
                low = middle + 1_int64
            end if
        end do
        if (position > int(block%column_ends(int(low)), int64) .and. &
            position <= int(block%column_ends(int(low+1_int64)), int64)) then
            column = low
        end if
    end function sparse_position_column

    pure logical function sparse_is_diagonal_position(block, position) result(is_diagonal)
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(in) :: position
        integer(int64) :: low, high, middle, end_value
        is_diagonal = .false.
        if (.not. allocated(block%column_ends)) return
        if (block%local_columns <= 0_int64) return
        low = 2_int64
        high = block%local_columns + 1_int64
        do while (low <= high)
            middle = low + (high - low) / 2_int64
            end_value = int(block%column_ends(int(middle)), int64)
            if (end_value == position) then
                is_diagonal = .true.
                return
            else if (end_value < position) then
                low = middle + 1_int64
            else
                high = middle - 1_int64
            end if
        end do
    end function sparse_is_diagonal_position

    ! ---- validation ----

    subroutine set_error(status, message, text)
        integer, intent(out) :: status
        character(*), intent(inout) :: message
        character(*), intent(in) :: text
        status = 1
        message = text
    end subroutine set_error

    subroutine validate_header_metadata(header, allow_layout_fixture, layout_only, text)
        type(angular_sparse_header), intent(in) :: header
        logical, intent(in) :: allow_layout_fixture
        logical, intent(out) :: layout_only
        character(*), intent(out) :: text
        integer(int64) :: core_electrons
        layout_only = .false.
        text = ""
        if (header%version /= sparse_format_version) then
            text = "unsupported format version"
            return
        end if
        if (header%endian_marker /= sparse_endian_marker) then
            text = "unsupported endian marker"
            return
        end if
        if (header%header_size /= sparse_header_bytes .or. header%block_entry_size /= sparse_block_entry_bytes) then
            text = "unsupported header or block entry size"
            return
        end if
        if (header%block_table_start /= int(sparse_header_bytes, int64)) then
            text = "block table must follow the header"
            return
        end if
        if (header%segment_capacity < 1 .or. header%segment_capacity > sparse_max_segment_capacity) then
            text = "segment_capacity out of range"
            return
        end if
        if (header%order_kind /= 0 .and. header%order_kind /= 1) then
            text = "order_kind must be 0 or 1"
            return
        end if
        if (header%rank_count < 1 .or. header%rank < 0 .or. header%rank >= header%rank_count) then
            text = "rank or rank_count invalid"
            return
        end if
        if (header%orbital_radix < 2 .or. header%orbital_count < 1 .or. &
            header%orbital_count >= int(header%orbital_radix, int64)) then
            text = "orbital radix or orbital count invalid"
            return
        end if
        if (header%max_multipole_rank == 0) then
            if (.not. allow_layout_fixture) then
                text = "max_multipole_rank must be a positive odd value"
                return
            end if
            layout_only = .true.
        else if (header%max_multipole_rank < 0 .or. mod(header%max_multipole_rank, 2) == 0) then
            text = "max_multipole_rank must be a positive odd value"
            return
        end if
        if (header%generation < 0_int64 .or. header%block_count < 1_int64 .or. &
            header%csf_count < 1_int64 .or. header%electron_count < 0_int64 .or. &
            header%core_subshell_count < 0_int64) then
            text = "generation or basis counts invalid"
            return
        end if
        core_electrons = checked_mul(header%core_subshell_count, 2_int64)
        if (core_electrons < 0_int64) then
            text = "core subshell count overflow"
            return
        end if
        if (core_electrons > header%electron_count) then
            text = "core subshells contain more electrons than the header electron count"
            return
        end if
        if (header%interaction_flags < 0 .or. &
            header%interaction_flags > sparse_interaction_diagonal_only + sparse_interaction_first_order) then
            text = "interaction_flags has unknown bits"
            return
        end if
        if (header%interaction_flags == sparse_interaction_diagonal_only + sparse_interaction_first_order) then
            text = "interaction_flags combines conflicting modes"
            return
        end if
        if (header%angular_convention /= 1) then
            text = "unsupported angular_convention"
            return
        end if
        if (.not. ieee_is_finite(header%cutoff) .or. header%cutoff < 0.0_real64) then
            text = "cutoff must be finite and nonnegative"
            return
        end if
        if (header%footer_start < 0_int64) then
            text = "footer_start must be nonnegative"
            return
        end if
        if (int(header%max_multipole_rank, int64) + 2_int64 > int(huge(0), int64)) then
            text = "channel count exceeds integer capacity"
        end if
    end subroutine validate_header_metadata

    subroutine validate_block_metadata(header, block, text)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        character(*), intent(out) :: text
        integer(int64) :: expected_columns, offset_columns
        text = ""
        if (block%two_j < 0 .or. mod(block%two_j, 2) /= mod(header%electron_count, 2_int64) .or. &
            (block%parity /= 1 .and. block%parity /= -1)) then
            text = "invalid block two_j or parity"
            return
        end if
        if (block%csf_count <= 0_int64 .or. block%cutoff < 0_int64 .or. block%cutoff > block%csf_count) then
            text = "invalid block CSF count or cutoff"
            return
        end if
        if (header%interaction_flags == 0 .and. block%cutoff /= 0_int64) then
            text = "full interaction requires zero block cutoff"
            return
        end if
        if (int(header%rank, int64) >= block%csf_count) then
            expected_columns = 0_int64
        else
            offset_columns = block%csf_count - 1_int64 - int(header%rank, int64)
            if (offset_columns < 0_int64) then
                text = "invalid block rank partition"
                return
            end if
            expected_columns = 1_int64 + offset_columns / int(header%rank_count, int64)
        end if
        if (block%local_columns /= expected_columns) then
            text = "block local column count does not match rank partition"
            return
        end if
        if (block%local_columns < 0_int64 .or. block%sparse_positions < 0_int64 .or. &
            block%group_count < 0_int64 .or. block%contribution_count < 0_int64) then
            text = "negative block dimension"
            return
        end if
        if (block%local_columns == 0_int64) then
            if (block%sparse_positions /= 0_int64 .or. block%group_count /= 0_int64 .or. &
                block%contribution_count /= 0_int64) then
                text = "empty rank must have zero local counts"
                return
            end if
        else
            if (block%sparse_positions < block%local_columns .or. &
                block%sparse_positions > sparse_max_local_position) then
                text = "sparse position count out of range"
                return
            end if
        end if
        if (block%group_count > block%contribution_count) then
            text = "group count exceeds contribution count"
            return
        end if
        if ((block%group_count == 0_int64) .neqv. (block%contribution_count == 0_int64)) then
            text = "group and contribution counts must both be zero or both positive"
            return
        end if
    end subroutine validate_block_metadata

    subroutine validate_sparse_arrays(header, block, text)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        character(*), intent(out) :: text
        integer(int64) :: column_index, position, first_position, last_position, previous_end, &
            row, previous_row, global_column
        logical :: allocated_all
        text = ""
        allocated_all = allocated(block%column_ends) .and. allocated(block%row_indices)
        if (.not. allocated_all) then
            text = "sparse arrays are not allocated"
            return
        end if
        if (int(size(block%column_ends, kind=int64), int64) /= block%local_columns + 1_int64 .or. &
            int(size(block%row_indices, kind=int64), int64) /= block%sparse_positions) then
            text = "sparse array lengths differ from block counts"
            return
        end if
        if (block%column_ends(1) /= 0_int32) then
            text = "column_ends must begin with zero"
            return
        end if
        if (int(block%column_ends(int(block%local_columns + 1_int64)), int64) /= block%sparse_positions) then
            text = "column_ends does not end at sparse_positions"
            return
        end if
        previous_end = 0_int64
        do column_index = 1_int64, block%local_columns
            last_position = int(block%column_ends(int(column_index + 1_int64)), int64)
            if (last_position <= previous_end .or. last_position > block%sparse_positions) then
                text = "column_ends is not strictly increasing within sparse_positions"
                return
            end if
        global_column = checked_add(int(header%rank, int64), 1_int64)
            if (global_column < 0_int64) then
                text = "global column index overflow"
                return
            end if
        row = checked_mul(column_index - 1_int64, int(header%rank_count, int64))
            if (row < 0_int64) then
                text = "global column index overflow"
                return
            end if
        global_column = checked_add(global_column, row)
            if (global_column < 0_int64) then
                text = "global column index overflow"
                return
            end if
            first_position = previous_end + 1_int64
            previous_row = 0_int64
            do position = first_position, last_position
                row = int(block%row_indices(int(position)), int64)
                if (position > first_position .and. row <= previous_row) then
                    text = "row indices must be strictly increasing within a column"
                    return
                end if
                if (row < 1_int64 .or. row > global_column) then
                    text = "row index outside its column"
                    return
                end if
                previous_row = row
            end do
            if (previous_row /= global_column) then
                text = "column does not end with its diagonal row"
                return
            end if
            previous_end = last_position
        end do
    end subroutine validate_sparse_arrays

    subroutine validate_t_label(header, label, text)
        type(angular_sparse_header), intent(in) :: header
        integer(int32), intent(in) :: label
        character(*), intent(out) :: text
        integer(int64) :: radix, value, orbital_a, orbital_b, reencoded
        text = ""
        radix = int(header%orbital_radix, int64)
        value = int(label, int64)
        if (value <= 0_int64) then
            text = "integral label must be positive"
            return
        end if
        orbital_a = value / radix
        orbital_b = mod(value, radix)
        if (orbital_a < 1_int64 .or. orbital_b < 1_int64 .or. orbital_a >= orbital_b .or. &
            orbital_b > header%orbital_count) then
            text = "invalid T integral label"
            return
        end if
        reencoded = orbital_a * radix + orbital_b
        if (reencoded /= value) then
            text = "T integral label does not round trip"
        end if
    end subroutine validate_t_label

    subroutine validate_v_label(header, multipole_rank, label, text)
        type(angular_sparse_header), intent(in) :: header
        integer(int64), intent(in) :: multipole_rank
        integer(int32), intent(in) :: label
        character(*), intent(out) :: text
        integer(int64) :: radix, base_squared, value, first_pair, second_pair, &
            orbital_a, orbital_b, orbital_c, orbital_d, reencoded
        text = ""
        radix = int(header%orbital_radix, int64)
        base_squared = radix * radix
        value = int(label, int64)
        if (value <= 0_int64) then
            text = "integral label must be positive"
            return
        end if
        first_pair = value / base_squared
        second_pair = mod(value, base_squared)
        if (first_pair < 1_int64 .or. second_pair < 1_int64 .or. &
            first_pair > second_pair .or. first_pair >= base_squared .or. second_pair >= base_squared) then
            text = "invalid V integral label"
            return
        end if
        orbital_a = first_pair / radix
        orbital_c = mod(first_pair, radix)
        orbital_b = second_pair / radix
        orbital_d = mod(second_pair, radix)
        if (orbital_a < 1_int64 .or. orbital_a > orbital_c .or. orbital_c > header%orbital_count .or. &
            orbital_b < 1_int64 .or. orbital_b > orbital_d .or. orbital_d > header%orbital_count) then
            text = "V integral label orbital index out of range or unordered"
            return
        end if
        reencoded = first_pair * base_squared + second_pair
        if (reencoded /= value) then
            text = "V integral label does not round trip"
            return
        end if
        if (multipole_rank == 0_int64 .and. orbital_a == orbital_c .and. orbital_b == orbital_d) then
            text = "direct monopole V(0) contribution must be excluded"
        end if
    end subroutine validate_v_label

    subroutine validate_directory_arrays(header, block, layout_only, text)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        logical, intent(in) :: layout_only
        character(*), intent(out) :: text
        integer(int64) :: channels, channel_index, group_index, group_start, group_end, first_offset, next_offset
        character(len=128) :: label_text
        text = ""
        ! Only group_count+1 indexes this directory. Contribution offsets stay
        ! int64 even when the payload cannot fit in a single in-memory array.
        if (block%group_count >= int(huge(0), int64)) then
            text = "block directory counts exceed integer index capacity"
            return
        end if
        channels = int(header%max_multipole_rank, int64) + 2_int64
        if (.not. allocated(block%channel_offsets) .or. .not. allocated(block%group_offsets) .or. &
            .not. allocated(block%labels)) then
            text = "directory arrays are not allocated"
            return
        end if
        if (int(size(block%channel_offsets, kind=int64), int64) /= channels + 1_int64 .or. &
            int(size(block%group_offsets, kind=int64), int64) /= block%group_count + 1_int64 .or. &
            int(size(block%labels, kind=int64), int64) /= block%group_count) then
            text = "directory array lengths differ from block counts"
            return
        end if
        if (block%channel_offsets(1) /= 0_int64) then
            text = "channel_offsets must begin with zero"
            return
        end if
        if (block%channel_offsets(int(channels + 1_int64)) /= block%group_count) then
            text = "channel_offsets must end at group_count"
            return
        end if
        do channel_index = 1_int64, channels
            if (block%channel_offsets(int(channel_index+1_int64)) < block%channel_offsets(int(channel_index))) then
                text = "channel_offsets must be nondecreasing"
                return
            end if
        end do
        if (block%group_offsets(1) /= 0_int64) then
            text = "group_offsets must begin with zero"
            return
        end if
        if (block%group_offsets(int(block%group_count + 1_int64)) /= block%contribution_count) then
            text = "group_offsets must end at contribution_count"
            return
        end if
        do group_index = 1_int64, block%group_count
            first_offset = block%group_offsets(int(group_index))
            next_offset = block%group_offsets(int(group_index + 1_int64))
            if (next_offset <= first_offset) then
                text = "every group must be nonempty"
                return
            end if
            if (block%labels(int(group_index)) <= 0) then
                text = "integral label must be positive"
                return
            end if
        end do
        do channel_index = 1_int64, channels
            group_start = block%channel_offsets(int(channel_index))
            group_end = block%channel_offsets(int(channel_index + 1_int64))
            do group_index = group_start + 1_int64, group_end
                if (group_index > group_start + 1_int64) then
                    if (block%labels(int(group_index)) <= block%labels(int(group_index-1_int64))) then
                        text = "integral labels must be strictly ascending within a channel"
                        return
                    end if
                end if
                if (.not. layout_only) then
                    if (channel_index == 1_int64) then
                        call validate_t_label(header, block%labels(int(group_index)), label_text)
                    else
                        call validate_v_label(header, channel_index - 2_int64, &
                            block%labels(int(group_index)), label_text)
                    end if
                    if (len_trim(label_text) /= 0) then
                        text = trim(label_text)
                        return
                    end if
                end if
            end do
        end do
    end subroutine validate_directory_arrays

    subroutine validate_payload_arrays(header, block, layout_only, text)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        logical, intent(in) :: layout_only
        character(*), intent(out) :: text
        integer(int64) :: contribution_offset, group_index, first_offset, next_offset, channel_index, &
            group_start, group_end, position
        text = ""
        if (block%group_count > int(huge(0), int64) .or. block%contribution_count > int(huge(0), int64)) then
            text = "block payload counts exceed integer index capacity"
            return
        end if
        if (.not. allocated(block%positions) .or. .not. allocated(block%coefficients)) then
            text = "payload arrays are not allocated"
            return
        end if
        if (int(size(block%positions, kind=int64), int64) /= block%contribution_count .or. &
            int(size(block%coefficients, kind=int64), int64) /= block%contribution_count) then
            text = "payload array lengths differ from contribution_count"
            return
        end if
        do contribution_offset = 1_int64, block%contribution_count
            position = int(block%positions(int(contribution_offset)), int64)
            if (position < 1_int64 .or. position > block%sparse_positions) then
                text = "contribution position outside sparse structure"
                return
            end if
            if (.not. ieee_is_finite(block%coefficients(int(contribution_offset)))) then
                text = "contribution coefficient is not finite"
                return
            end if
        end do
        if (header%order_kind == 1) then
            do group_index = 1_int64, block%group_count
                first_offset = block%group_offsets(int(group_index))
                next_offset = block%group_offsets(int(group_index + 1_int64))
                do contribution_offset = first_offset + 2_int64, next_offset
                    if (block%positions(int(contribution_offset)) < &
                        block%positions(int(contribution_offset - 1_int64))) then
                        text = "canonical order requires nondecreasing positions within a group"
                        return
                    end if
                end do
            end do
        end if
        if (.not. layout_only) then
            if (.not. allocated(block%column_ends)) then
                text = "sparse column_ends required for diagonal checks"
                return
            end if
            channel_index = 1_int64
            group_start = block%channel_offsets(int(channel_index))
            group_end = block%channel_offsets(int(channel_index+1_int64))
            do group_index = group_start + 1_int64, group_end
                first_offset = block%group_offsets(int(group_index))
                next_offset = block%group_offsets(int(group_index + 1_int64))
                do contribution_offset = first_offset + 1_int64, next_offset
                    position = int(block%positions(int(contribution_offset)), int64)
                    if (sparse_is_diagonal_position(block, position)) then
                        text = "T contribution on a diagonal position"
                        return
                    end if
                end do
            end do
        end if
    end subroutine validate_payload_arrays

    ! ---- byte-level builders ----

    subroutine build_sparse_bytes(block, bytes, ok)
        type(angular_sparse_block), intent(in) :: block
        character(len=:), allocatable, intent(out) :: bytes
        logical, intent(out) :: ok
        integer(int64) :: logical_length, total_length
        integer :: index, offset
        ok = .false.
        logical_length = checked_add(block%local_columns, 1_int64)
        if (logical_length < 0_int64) return
        logical_length = checked_add(logical_length, block%sparse_positions)
        if (logical_length < 0_int64) return
        logical_length = checked_mul(logical_length, 4_int64)
        if (logical_length < 0_int64) return
        total_length = checked_align8(logical_length)
        if (total_length < 0_int64) return
        if (total_length > int(huge(0), int64)) return
        allocate(character(len=int(total_length)) :: bytes)
        offset = 0
        do index = 1, int(block%local_columns + 1_int64)
            bytes(offset+1:offset+4) = put_i32(block%column_ends(index))
            offset = offset + 4
        end do
        do index = 1, int(block%sparse_positions)
            bytes(offset+1:offset+4) = put_i32(block%row_indices(index))
            offset = offset + 4
        end do
        if (offset < len(bytes)) bytes(offset+1:) = zero_bytes(total_length - int(offset, int64))
        ok = .true.
    end subroutine build_sparse_bytes

    subroutine build_directory_bytes(header, block, bytes, ok)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: block
        character(len=:), allocatable, intent(out) :: bytes
        logical, intent(out) :: ok
        integer(int64) :: channels, logical_length, total_length, offset, term
        integer :: index
        ok = .false.
        channels = int(header%max_multipole_rank, int64) + 2_int64
        term = checked_add(channels, 1_int64)
        if (term < 0_int64) return
        logical_length = checked_mul(term, 8_int64)
        if (logical_length < 0_int64) return
        term = checked_add(block%group_count, 1_int64)
        if (term < 0_int64) return
        term = checked_mul(term, 8_int64)
        if (term < 0_int64) return
        logical_length = checked_add(logical_length, term)
        if (logical_length < 0_int64) return
        term = checked_mul(block%group_count, 4_int64)
        if (term < 0_int64) return
        logical_length = checked_add(logical_length, term)
        if (logical_length < 0_int64) return
        total_length = checked_align8(logical_length)
        if (total_length < 0_int64) return
        if (total_length > int(huge(0), int64)) return
        allocate(character(len=int(total_length)) :: bytes)
        offset = 0_int64
        do index = 1, int(channels + 1_int64)
            bytes(int(offset)+1:int(offset)+8) = put_i64(block%channel_offsets(index))
            offset = offset + 8_int64
        end do
        do index = 1, int(block%group_count + 1_int64)
            bytes(int(offset)+1:int(offset)+8) = put_i64(block%group_offsets(index))
            offset = offset + 8_int64
        end do
        do index = 1, int(block%group_count)
            bytes(int(offset)+1:int(offset)+4) = put_i32(block%labels(index))
            offset = offset + 4_int64
        end do
        if (offset < total_length) bytes(int(offset)+1:int(total_length)) = &
            zero_bytes(total_length - offset)
        ok = .true.
    end subroutine build_directory_bytes

    subroutine build_segment_payload(block, first_contribution, count, payload, ok)
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(in) :: first_contribution, count
        character(len=:), allocatable, intent(out) :: payload
        logical, intent(out) :: ok
        integer(int64) :: position_length, aligned_position_length, total_length, offset
        integer :: index
        ok = .false.
        if (.not. checked_segment_length(count, total_length)) return
        if (total_length > int(huge(0), int64)) return
        position_length = 4_int64 * count
        aligned_position_length = align8(position_length)
        allocate(character(len=int(total_length)) :: payload)
        offset = first_contribution
        do index = 1, int(count)
            payload(4*(index-1)+1:4*index) = put_i32(block%positions(int(offset)))
            offset = offset + 1_int64
        end do
        if (aligned_position_length > position_length) then
            payload(int(position_length)+1:int(aligned_position_length)) = &
                zero_bytes(aligned_position_length - position_length)
        end if
        offset = first_contribution
        do index = 1, int(count)
            payload(int(aligned_position_length)+8*(index-1)+1:int(aligned_position_length)+8*index) = &
                put_f64(block%coefficients(int(offset)))
            offset = offset + 1_int64
        end do
        ok = .true.
    end subroutine build_segment_payload

    subroutine build_header_bytes(header, bytes)
        type(angular_sparse_header), intent(in) :: header
        character(len=:), allocatable, intent(out) :: bytes
        bytes = sparse_magic // put_i32(header%version) // put_i32(header%endian_marker) // &
            put_i32(header%header_size) // put_i32(header%block_entry_size) // put_i32(header%segment_capacity) // &
            put_i32(header%order_kind) // put_i32(header%rank) // put_i32(header%rank_count) // &
            put_i32(header%orbital_radix) // put_i32(header%max_multipole_rank) // &
            put_i64(header%generation) // put_i64(header%block_count) // put_i64(header%csf_count) // &
            put_i64(header%orbital_count) // put_i64(header%electron_count) // put_i64(header%core_subshell_count) // &
            i8_array_char(header%basis_sha256) // put_i64(header%block_table_start) // &
            put_i64(header%footer_start) // put_f64(header%cutoff) // put_i32(header%interaction_flags) // &
            put_i32(header%angular_convention)
    end subroutine build_header_bytes

    subroutine build_block_entry_bytes(block, sparse_offset, directory_offset, data_offset, block_end, bytes)
        type(angular_sparse_block), intent(in) :: block
        integer(int64), intent(in) :: sparse_offset, directory_offset, data_offset, block_end
        character(len=:), allocatable, intent(out) :: bytes
        bytes = put_i32(block%two_j) // put_i32(block%parity) // put_i64(block%csf_count) // &
            put_i64(block%cutoff) // put_i64(block%local_columns) // put_i64(block%sparse_positions) // &
            put_i64(block%group_count) // put_i64(block%contribution_count) // put_i64(sparse_offset) // &
            put_i64(directory_offset) // put_i64(data_offset) // put_i64(block_end)
    end subroutine build_block_entry_bytes

    subroutine decode_block_entry(entry, block, status, message)
        character(len=*), intent(in) :: entry
        type(angular_sparse_block), intent(out) :: block
        integer, intent(out) :: status
        character(*), intent(out) :: message
        status = 0
        message = ""
        if (len(entry) /= sparse_block_entry_bytes) then
            call set_error(status, message, "block table entry has wrong size")
            return
        end if
        block%two_j = get_i32(entry, 1)
        block%parity = get_i32(entry, 5)
        block%csf_count = get_i64(entry, 9)
        block%cutoff = get_i64(entry, 17)
        block%local_columns = get_i64(entry, 25)
        block%sparse_positions = get_i64(entry, 33)
        block%group_count = get_i64(entry, 41)
        block%contribution_count = get_i64(entry, 49)
        block%sparse_offset = get_i64(entry, 57)
        block%directory_offset = get_i64(entry, 65)
        block%data_offset = get_i64(entry, 73)
        block%block_end = get_i64(entry, 81)
    end subroutine decode_block_entry

    ! ---- writer ----

    subroutine write_angular_sparse_file(path, header, blocks, status, message, allow_layout_fixture)
        character(*), intent(in) :: path
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(in) :: blocks(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        logical, intent(in), optional :: allow_layout_fixture
        type(angular_sparse_header) :: output_header
        integer(int64) :: block_count, sparse_offsets(size(blocks)), directory_offsets(size(blocks)), &
            data_offsets(size(blocks)), block_ends(size(blocks)), footer_start, file_length, next_offset, &
            sparse_length, directory_length, data_length, segment_count, segment_index, first_contribution, &
            count, table_length, actual_size, total_csf
        integer :: unit, io_status, block_index, table_offset
        character(len=:), allocatable :: sparse_bytes, directory_bytes, segment_payload, table_bytes, &
            footer_bytes, header_bytes, entry_bytes
        character(len=512) :: text
        logical :: allow_layout, layout_only, ok, write_ok

        status = 0
        message = ""
        allow_layout = .false.
        if (present(allow_layout_fixture)) allow_layout = allow_layout_fixture
        block_count = int(size(blocks), int64)
        if (block_count < 1_int64 .or. header%block_count /= block_count) then
            call set_error(status, message, "block_count must match the number of blocks")
            return
        end if
        if (size(blocks) < 1) then
            call set_error(status, message, "at least one block is required")
            return
        end if
        output_header = header
        output_header%block_count = block_count
        output_header%block_table_start = int(sparse_header_bytes, int64)
        call validate_header_metadata(output_header, allow_layout, layout_only, text)
        if (len_trim(text) /= 0) then
            call set_error(status, message, "header: "//trim(text))
            return
        end if
        total_csf = 0_int64
        do block_index = 1, size(blocks)
            call validate_block_metadata(output_header, blocks(block_index), text)
            if (len_trim(text) /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": "//trim(text))
                return
            end if
            call validate_sparse_arrays(output_header, blocks(block_index), text)
            if (len_trim(text) /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": "//trim(text))
                return
            end if
            call validate_directory_arrays(output_header, blocks(block_index), layout_only, text)
            if (len_trim(text) /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": "//trim(text))
                return
            end if
            call validate_payload_arrays(output_header, blocks(block_index), layout_only, text)
            if (len_trim(text) /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": "//trim(text))
                return
            end if
        total_csf = checked_add(total_csf, blocks(block_index)%csf_count)
            if (total_csf < 0_int64) then
                call set_error(status, message, "block CSF total overflow")
                return
            end if
        end do
        if (total_csf /= output_header%csf_count) then
            call set_error(status, message, "sum of block CSF counts differs from header csf_count")
            return
        end if

        next_offset = checked_mul(block_count, int(sparse_block_entry_bytes, int64))
        if (next_offset < 0_int64) then
            call set_error(status, message, "block table length overflow")
            return
        end if
        next_offset = checked_add(next_offset, int(sparse_header_bytes, int64))
        if (next_offset < 0_int64) then
            call set_error(status, message, "block table start overflow")
            return
        end if
        do block_index = 1, size(blocks)
            call compute_block_sparse_length(blocks(block_index), sparse_length, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": sparse length overflow")
                return
            end if
            sparse_offsets(block_index) = next_offset
        directory_offsets(block_index) = checked_add(next_offset, sparse_length)
            if (directory_offsets(block_index) < 0_int64) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": directory offset overflow")
                return
            end if
            call compute_block_directory_length(output_header, blocks(block_index), directory_length, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": directory length overflow")
                return
            end if
                data_offsets(block_index) = checked_add(directory_offsets(block_index), directory_length)
            if (data_offsets(block_index) < 0_int64) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": data offset overflow")
                return
            end if
            call compute_block_data_length(output_header, blocks(block_index), data_length, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": data length overflow")
                return
            end if
        block_ends(block_index) = checked_add(data_offsets(block_index), data_length)
            if (block_ends(block_index) < 0_int64) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": block end overflow")
                return
            end if
            next_offset = block_ends(block_index)
        end do
        footer_start = next_offset
        file_length = checked_add(footer_start, int(sparse_footer_bytes, int64))
        if (file_length < 0_int64) then
            call set_error(status, message, "footer offset overflow")
            return
        end if
        output_header%footer_start = footer_start

        call build_header_bytes(output_header, header_bytes)
        if (len(header_bytes) /= sparse_header_bytes) then
            call set_error(status, message, "internal header byte count mismatch")
            return
        end if
        table_length = checked_mul(block_count, int(sparse_block_entry_bytes, int64))
        if (table_length < 0_int64) then
            call set_error(status, message, "block table length overflow")
            return
        end if
        if (table_length > int(huge(0), int64)) then
            call set_error(status, message, "block table exceeds addressable size")
            return
        end if
        allocate(character(len=int(table_length)) :: table_bytes)
        do block_index = 1, size(blocks)
            call build_block_entry_bytes(blocks(block_index), sparse_offsets(block_index), &
                directory_offsets(block_index), data_offsets(block_index), block_ends(block_index), entry_bytes)
            table_offset = (block_index-1)*sparse_block_entry_bytes
            table_bytes(table_offset+1:table_offset+sparse_block_entry_bytes) = entry_bytes
        end do
        footer_bytes = put_i64(file_length) // put_i64(output_header%generation) // sparse_footer_magic

        open(newunit=unit, file=trim(path), form="unformatted", access="stream", status="replace", &
            action="readwrite", iostat=io_status)
        if (io_status /= 0) then
            call set_error(status, message, "cannot open output file: "//trim(path))
            return
        end if
        write_ok = .true.
        write(unit, iostat=io_status) header_bytes
        if (io_status /= 0) write_ok = .false.
        if (write_ok) then
            write(unit, iostat=io_status) table_bytes
            if (io_status /= 0) write_ok = .false.
        end if
        do block_index = 1, size(blocks)
            if (.not. write_ok) exit
            call build_sparse_bytes(blocks(block_index), sparse_bytes, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": sparse byte build failed")
                close(unit)
                return
            end if
            if (len(sparse_bytes) > 0) write(unit, iostat=io_status) sparse_bytes
            if (io_status /= 0) then
                write_ok = .false.
                exit
            end if
            call build_directory_bytes(output_header, blocks(block_index), directory_bytes, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": directory byte build failed")
                close(unit)
                return
            end if
            write(unit, iostat=io_status) directory_bytes
            if (io_status /= 0) then
                write_ok = .false.
                exit
            end if
            if (blocks(block_index)%contribution_count > 0_int64) then
                segment_count = sparse_segment_count(output_header%segment_capacity, &
                    blocks(block_index)%contribution_count)
                do segment_index = 0_int64, segment_count - 1_int64
                    first_contribution = segment_index*int(output_header%segment_capacity, int64) + 1_int64
                    count = min(int(output_header%segment_capacity, int64), &
                        blocks(block_index)%contribution_count - first_contribution + 1_int64)
                    call build_segment_payload(blocks(block_index), first_contribution, count, &
                        segment_payload, ok)
                    if (.not. ok) then
                        call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                            ": segment payload build failed")
                        close(unit)
                        return
                    end if
                    write(unit, iostat=io_status) segment_payload
                    if (io_status /= 0) then
                        write_ok = .false.
                        exit
                    end if
                end do
            end if
        end do
        if (write_ok) then
            write(unit, iostat=io_status) footer_bytes
            if (io_status /= 0) write_ok = .false.
        end if
        if (write_ok) then
            flush(unit, iostat=io_status)
            if (io_status /= 0) write_ok = .false.
        end if
        if (write_ok) then
            close(unit, iostat=io_status)
            if (io_status /= 0) then
                call set_error(status, message, "close failed for "//trim(path))
                return
            end if
        else
            close(unit)
            call set_error(status, message, "write failed for "//trim(path))
            return
        end if
        actual_size = -1_int64
        inquire(file=trim(path), size=actual_size, iostat=io_status)
        if (io_status /= 0 .or. actual_size /= file_length) then
            call set_error(status, message, "written length differs from predicted length for "//trim(path))
        end if
    end subroutine write_angular_sparse_file

    ! ---- reader ----

    subroutine close_angular_sparse_file(file, status, message)
        type(angular_sparse_file), intent(inout) :: file
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer :: io_status
        status = 0
        message = ""
        if (file%unit /= -1) then
            close(file%unit, iostat=io_status)
            file%unit = -1
            if (io_status /= 0) call set_error(status, message, "close failed for angular sparse input")
        end if
    end subroutine close_angular_sparse_file

    subroutine open_angular_sparse_file(path, file, status, message, allow_layout_fixture)
        character(*), intent(in) :: path
        type(angular_sparse_file), intent(out) :: file
        integer, intent(out) :: status
        character(*), intent(out) :: message
        logical, intent(in), optional :: allow_layout_fixture
        integer :: unit, io_status, block_index, array_status
        integer(int64) :: file_size, block_count, channels, expected_offset, sparse_length, &
            directory_length, data_length, expected_footer_start, table_length, csf_sum, &
            stored_footer_length, stored_generation, expected_directory, expected_data, &
            expected_block_end
        character(len=:), allocatable :: header_bytes, table_bytes, footer_bytes, entry_bytes
        character(len=512) :: text
        logical :: layout_only, ok

        status = 0
        message = ""
        file%unit = -1
        file%allow_layout_fixture = .false.
        if (present(allow_layout_fixture)) file%allow_layout_fixture = allow_layout_fixture
        file%layout_only = .false.
        open(newunit=unit, file=trim(path), form="unformatted", access="stream", status="old", &
            action="read", iostat=io_status)
        if (io_status /= 0) then
            call set_error(status, message, "cannot open input file: "//trim(path))
            return
        end if
        file%unit = unit
        inquire(unit=unit, size=file_size, iostat=io_status)
        if (io_status /= 0 .or. file_size < int(sparse_header_bytes, int64)) then
            call set_error(status, message, "cannot query input file size or file too small")
            call abort_open(file)
            return
        end if
        file%file_size = file_size
        allocate(character(len=sparse_header_bytes) :: header_bytes)
        read(unit, pos=1_int64, iostat=io_status) header_bytes
        if (io_status /= 0) then
            call set_error(status, message, "cannot read file header")
            call abort_open(file)
            return
        end if
        if (header_bytes(1:8) /= sparse_magic) then
            call set_error(status, message, "invalid file magic")
            call abort_open(file)
            return
        end if
        file%header%version = get_i32(header_bytes, 9)
        file%header%endian_marker = get_i32(header_bytes, 13)
        file%header%header_size = get_i32(header_bytes, 17)
        file%header%block_entry_size = get_i32(header_bytes, 21)
        file%header%segment_capacity = get_i32(header_bytes, 25)
        file%header%order_kind = get_i32(header_bytes, 29)
        file%header%rank = get_i32(header_bytes, 33)
        file%header%rank_count = get_i32(header_bytes, 37)
        file%header%orbital_radix = get_i32(header_bytes, 41)
        file%header%max_multipole_rank = get_i32(header_bytes, 45)
        file%header%generation = get_i64(header_bytes, 49)
        file%header%block_count = get_i64(header_bytes, 57)
        file%header%csf_count = get_i64(header_bytes, 65)
        file%header%orbital_count = get_i64(header_bytes, 73)
        file%header%electron_count = get_i64(header_bytes, 81)
        file%header%core_subshell_count = get_i64(header_bytes, 89)
        file%header%basis_sha256 = char_to_i8_array(header_bytes(97:128))
        file%header%block_table_start = get_i64(header_bytes, 129)
        file%header%footer_start = get_i64(header_bytes, 137)
        file%header%cutoff = get_f64(header_bytes, 145)
        file%header%interaction_flags = get_i32(header_bytes, 153)
        file%header%angular_convention = get_i32(header_bytes, 157)
        call validate_header_metadata(file%header, file%allow_layout_fixture, layout_only, text)
        if (len_trim(text) /= 0) then
            call set_error(status, message, "header: "//trim(text))
            call abort_open(file)
            return
        end if
        file%layout_only = layout_only
        block_count = file%header%block_count
        if (file_size < int(sparse_header_bytes + sparse_footer_bytes, int64)) then
            call set_error(status, message, "file is too small for header and footer")
            call abort_open(file)
            return
        end if
        table_length = checked_mul(block_count, int(sparse_block_entry_bytes, int64))
        if (table_length < 0_int64) then
            call set_error(status, message, "block table length overflow")
            call abort_open(file)
            return
        end if
        if (table_length > int(huge(0), int64)) then
            call set_error(status, message, "block table exceeds addressable size")
            call abort_open(file)
            return
        end if
        expected_offset = checked_add(int(sparse_header_bytes, int64), table_length)
        if (expected_offset < 0_int64) then
            call set_error(status, message, "block table end overflow")
            call abort_open(file)
            return
        end if
        if (file_size - int(sparse_footer_bytes, int64) < expected_offset) then
            call set_error(status, message, "block table exceeds file bounds")
            call abort_open(file)
            return
        end if
        expected_footer_start = file_size - int(sparse_footer_bytes, int64)
        if (file%header%footer_start /= expected_footer_start) then
            call set_error(status, message, "footer offset does not match file length")
            call abort_open(file)
            return
        end if
        allocate(character(len=int(table_length)) :: table_bytes)
        read(unit, pos=int(sparse_header_bytes, int64)+1_int64, iostat=io_status) table_bytes
        if (io_status /= 0) then
            call set_error(status, message, "cannot read block table")
            call abort_open(file)
            return
        end if
        allocate(character(len=sparse_footer_bytes) :: footer_bytes)
        read(unit, pos=expected_footer_start+1_int64, iostat=io_status) footer_bytes
        if (io_status /= 0) then
            call set_error(status, message, "cannot read footer")
            call abort_open(file)
            return
        end if
        if (footer_bytes(17:24) /= sparse_footer_magic) then
            call set_error(status, message, "invalid footer magic")
            call abort_open(file)
            return
        end if
        stored_footer_length = get_i64(footer_bytes, 1)
        stored_generation = get_i64(footer_bytes, 9)
        if (stored_footer_length /= file_size .or. stored_generation /= file%header%generation) then
            call set_error(status, message, "footer length or generation mismatch")
            call abort_open(file)
            return
        end if
        if (block_count > int(huge(0), int64)) then
            call set_error(status, message, "block count exceeds addressable size")
            call abort_open(file)
            return
        end if
        allocate(file%blocks(int(block_count)), stat=io_status)
        if (io_status /= 0) then
            call set_error(status, message, "cannot allocate block table")
            call abort_open(file)
            return
        end if
        channels = int(file%header%max_multipole_rank, int64) + 2_int64
        if (channels < 2_int64) then
            call set_error(status, message, "invalid channel count")
            call abort_open(file)
            return
        end if
        expected_offset = int(sparse_header_bytes, int64) + table_length
        csf_sum = 0_int64
        do block_index = 1, int(block_count)
            entry_bytes = table_bytes((block_index-1)*sparse_block_entry_bytes+1: &
                block_index*sparse_block_entry_bytes)
            call decode_block_entry(entry_bytes, file%blocks(block_index), array_status, text)
            if (array_status /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": "//trim(text))
                call abort_open(file)
                return
            end if
            call validate_block_metadata(file%header, file%blocks(block_index), text)
            if (len_trim(text) /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))//": "//trim(text))
                call abort_open(file)
                return
            end if
            if (file%blocks(block_index)%sparse_offset /= expected_offset) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": sparse offset is not contiguous")
                call abort_open(file)
                return
            end if
            call compute_block_sparse_length(file%blocks(block_index), sparse_length, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": sparse region length overflow")
                call abort_open(file)
                return
            end if
            expected_directory = checked_add(file%blocks(block_index)%sparse_offset, sparse_length)
            if (expected_directory < 0_int64) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": directory offset overflow")
                call abort_open(file)
                return
            end if
            if (file%blocks(block_index)%directory_offset /= expected_directory) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": directory offset is not contiguous")
                call abort_open(file)
                return
            end if
            call compute_block_directory_length(file%header, file%blocks(block_index), directory_length, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": directory region length overflow")
                call abort_open(file)
                return
            end if
            expected_data = checked_add(file%blocks(block_index)%directory_offset, directory_length)
            if (expected_data < 0_int64) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": data offset overflow")
                call abort_open(file)
                return
            end if
            if (file%blocks(block_index)%data_offset /= expected_data) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": data offset is not contiguous")
                call abort_open(file)
                return
            end if
            call compute_block_data_length(file%header, file%blocks(block_index), data_length, ok)
            if (.not. ok) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": data region length overflow")
                call abort_open(file)
                return
            end if
            expected_block_end = checked_add(file%blocks(block_index)%data_offset, data_length)
            if (expected_block_end < 0_int64) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": block end overflow")
                call abort_open(file)
                return
            end if
            if (file%blocks(block_index)%block_end /= expected_block_end) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": block end offset is inconsistent")
                call abort_open(file)
                return
            end if
            if (file%blocks(block_index)%block_end > expected_footer_start) then
                call set_error(status, message, "block "//trim(int_to_text(block_index))// &
                    ": block extends beyond footer")
                call abort_open(file)
                return
            end if
        csf_sum = checked_add(csf_sum, file%blocks(block_index)%csf_count)
            if (csf_sum < 0_int64) then
                call set_error(status, message, "block CSF total overflow")
                call abort_open(file)
                return
            end if
            expected_offset = file%blocks(block_index)%block_end
        end do
        if (expected_offset /= file%header%footer_start) then
            call set_error(status, message, "block end differs from footer start")
            call abort_open(file)
            return
        end if
        if (csf_sum /= file%header%csf_count) then
            call set_error(status, message, "sum of block CSF counts differs from header csf_count")
            call abort_open(file)
            return
        end if
    end subroutine open_angular_sparse_file

    subroutine abort_open(file)
        type(angular_sparse_file), intent(inout) :: file
        if (file%unit /= -1) close(file%unit)
        file%unit = -1
    end subroutine abort_open

    subroutine check_open_file(file, status, message)
        type(angular_sparse_file), intent(in) :: file
        integer, intent(out) :: status
        character(*), intent(out) :: message
        status = 0
        message = ""
        if (file%unit == -1 .or. .not. allocated(file%blocks)) then
            call set_error(status, message, "angular sparse file is not open")
        end if
    end subroutine check_open_file

    subroutine read_zero_padded_region(file, offset, logical_length, region_length, bytes, status, message)
        type(angular_sparse_file), intent(in) :: file
        integer(int64), intent(in) :: offset, logical_length, region_length
        character(len=:), allocatable, intent(out) :: bytes
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer :: io_status
        status = 0
        message = ""
        if (region_length < logical_length .or. region_length > int(huge(0), int64)) then
            call set_error(status, message, "region length invalid or exceeds addressable memory")
            return
        end if
        allocate(character(len=int(region_length)) :: bytes)
        if (region_length > 0_int64) then
            read(file%unit, pos=offset+1_int64, iostat=io_status) bytes
            if (io_status /= 0) then
                call set_error(status, message, "short read in angular sparse region")
                return
            end if
        end if
        if (region_length > logical_length) then
            if (.not. all_zero_chars(bytes(int(logical_length)+1:int(region_length)))) then
                call set_error(status, message, "non-zero padding byte in angular sparse region")
            end if
        end if
    end subroutine read_zero_padded_region

    subroutine decode_sparse_arrays(block, bytes, status, message)
        type(angular_sparse_block), intent(inout) :: block
        character(*), intent(in) :: bytes
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer(int64) :: columns, positions, index, logical_length
        integer :: alloc_status
        status = 0
        message = ""
        columns = block%local_columns
        positions = block%sparse_positions
        logical_length = checked_add(columns, 1_int64)
        if (logical_length < 0_int64) then
            call set_error(status, message, "sparse array sizes overflow")
            return
        end if
        if (positions > int(huge(0), int64) - logical_length) then
            call set_error(status, message, "sparse array sizes overflow")
            return
        end if
        logical_length = 4_int64*(logical_length + positions)
        if (logical_length > int(huge(0), int64)) then
            call set_error(status, message, "sparse region exceeds addressable size")
            return
        end if
        if (int(len(bytes), int64) < logical_length) then
            call set_error(status, message, "sparse region too short")
            return
        end if
        allocate(block%column_ends(int(columns + 1_int64)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate column_ends")
            return
        end if
        allocate(block%row_indices(int(positions)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate row_indices")
            return
        end if
        do index = 1_int64, columns + 1_int64
            block%column_ends(int(index)) = get_i32(bytes, 4*int(index-1_int64)+1)
        end do
        do index = 1_int64, positions
            block%row_indices(int(index)) = get_i32(bytes, 4*int(columns+1_int64+index-1_int64)+1)
        end do
    end subroutine decode_sparse_arrays

    subroutine decode_directory_arrays(header, block, bytes, status, message)
        type(angular_sparse_header), intent(in) :: header
        type(angular_sparse_block), intent(inout) :: block
        character(*), intent(in) :: bytes
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer(int64) :: channels, groups, index, logical_length
        integer :: alloc_status
        status = 0
        message = ""
        channels = int(header%max_multipole_rank, int64) + 2_int64
        groups = block%group_count
        if (channels > int(huge(0), int64) - 1_int64 .or. groups > int(huge(0), int64) - 1_int64) then
            call set_error(status, message, "directory array sizes overflow")
            return
        end if
        logical_length = 8_int64*(channels+1_int64) + 8_int64*(groups+1_int64) + 4_int64*groups
        if (logical_length > int(huge(0), int64)) then
            call set_error(status, message, "directory region exceeds addressable size")
            return
        end if
        if (int(len(bytes), int64) < logical_length) then
            call set_error(status, message, "directory region too short")
            return
        end if
        allocate(block%channel_offsets(int(channels+1_int64)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate channel_offsets")
            return
        end if
        allocate(block%group_offsets(int(groups+1_int64)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate group_offsets")
            return
        end if
        allocate(block%labels(int(groups)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate labels")
            return
        end if
        do index = 1_int64, channels+1_int64
            block%channel_offsets(int(index)) = get_i64(bytes, 8*int(index-1_int64)+1)
        end do
        do index = 1_int64, groups+1_int64
            block%group_offsets(int(index)) = get_i64(bytes, 8*int(channels+1_int64+index-1_int64)+1)
        end do
        do index = 1_int64, groups
            block%labels(int(index)) = get_i32(bytes, 8*int(channels+groups+2_int64) + 4*int(index-1_int64) + 1)
        end do
    end subroutine decode_directory_arrays

    subroutine read_angular_sparse_sparse(file, block_index, column_ends, row_indices, status, message)
        type(angular_sparse_file), intent(in) :: file
        integer(int64), intent(in) :: block_index
        integer(int32), allocatable, intent(out) :: column_ends(:), row_indices(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(angular_sparse_block) :: block
        character(len=:), allocatable :: bytes
        character(len=512) :: text
        integer(int64) :: logical_length, region_length
        logical :: ok

        call check_open_file(file, status, message)
        if (status /= 0) return
        if (block_index < 1_int64 .or. block_index > int(size(file%blocks), int64)) then
            call set_error(status, message, "block index out of range")
            return
        end if
        block = file%blocks(int(block_index))
        call compute_block_sparse_length(block, region_length, ok)
        if (.not. ok) then
            call set_error(status, message, "sparse region length overflow")
            return
        end if
        logical_length = checked_add(block%local_columns, 1_int64)
        if (logical_length < 0_int64) then
            call set_error(status, message, "sparse logical length overflow")
            return
        end if
        logical_length = checked_add(logical_length, block%sparse_positions)
        if (logical_length < 0_int64) then
            call set_error(status, message, "sparse logical length overflow")
            return
        end if
        logical_length = checked_mul(logical_length, 4_int64)
        if (logical_length < 0_int64) then
            call set_error(status, message, "sparse logical length overflow")
            return
        end if
        call read_zero_padded_region(file, block%sparse_offset, logical_length, region_length, bytes, &
            status, message)
        if (status /= 0) return
        call decode_sparse_arrays(block, bytes, status, message)
        if (status /= 0) return
        call validate_sparse_arrays(file%header, block, text)
        if (len_trim(text) /= 0) then
            call set_error(status, message, "block "//trim(int_to_text(int(block_index)))//": "//trim(text))
            return
        end if
        call move_alloc(block%column_ends, column_ends)
        call move_alloc(block%row_indices, row_indices)
    end subroutine read_angular_sparse_sparse

    subroutine read_angular_sparse_directory(file, block_index, channel_offsets, group_offsets, labels, &
        status, message)
        type(angular_sparse_file), intent(in) :: file
        integer(int64), intent(in) :: block_index
        integer(int64), allocatable, intent(out) :: channel_offsets(:), group_offsets(:)
        integer(int32), allocatable, intent(out) :: labels(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(angular_sparse_block) :: block
        character(len=:), allocatable :: bytes
        character(len=512) :: text
        integer(int64) :: channels, groups, logical_length, region_length, first_part, second_part
        logical :: ok

        call check_open_file(file, status, message)
        if (status /= 0) return
        if (block_index < 1_int64 .or. block_index > int(size(file%blocks), int64)) then
            call set_error(status, message, "block index out of range")
            return
        end if
        block = file%blocks(int(block_index))
        call compute_block_directory_length(file%header, block, region_length, ok)
        if (.not. ok) then
            call set_error(status, message, "directory region length overflow")
            return
        end if
        channels = int(file%header%max_multipole_rank, int64) + 2_int64
        logical_length = checked_add(channels, 1_int64)
        if (logical_length < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        first_part = checked_mul(logical_length, 8_int64)
        if (first_part < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        logical_length = checked_add(block%group_count, 1_int64)
        if (logical_length < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        second_part = checked_mul(logical_length, 8_int64)
        if (second_part < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        logical_length = checked_add(first_part, second_part)
        if (logical_length < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        first_part = checked_mul(block%group_count, 4_int64)
        if (first_part < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        logical_length = checked_add(logical_length, first_part)
        if (logical_length < 0_int64) then
            call set_error(status, message, "directory logical length overflow")
            return
        end if
        groups = block%group_count
        call read_zero_padded_region(file, block%directory_offset, logical_length, region_length, bytes, &
            status, message)
        if (status /= 0) return
        call decode_directory_arrays(file%header, block, bytes, status, message)
        if (status /= 0) return
        call validate_directory_arrays(file%header, block, file%layout_only, text)
        if (len_trim(text) /= 0) then
            call set_error(status, message, "block "//trim(int_to_text(int(block_index)))//": "//trim(text))
            return
        end if
        if (int(size(block%channel_offsets, kind=int64), int64) /= channels + 1_int64 .or. &
            int(size(block%group_offsets, kind=int64), int64) /= groups + 1_int64 .or. &
            int(size(block%labels, kind=int64), int64) /= groups) then
            call set_error(status, message, "directory array sizes inconsistent")
            return
        end if
        call move_alloc(block%channel_offsets, channel_offsets)
        call move_alloc(block%group_offsets, group_offsets)
        call move_alloc(block%labels, labels)
    end subroutine read_angular_sparse_directory

    pure integer(int64) function find_group_for_contribution(group_offsets, group_count, contribution) &
        result(group_index)
        integer(int64), intent(in) :: group_offsets(:), group_count, contribution
        integer(int64) :: low, high, middle
        group_index = 0_int64
        if (group_count < 1_int64 .or. contribution < 1_int64) return
        low = 1_int64
        high = group_count
        do while (low <= high)
            middle = low + (high - low) / 2_int64
            if (group_offsets(int(middle+1_int64)) < contribution) then
                low = middle + 1_int64
            else if (group_offsets(int(middle)) >= contribution) then
                high = middle - 1_int64
            else
                group_index = middle
                return
            end if
        end do
    end function find_group_for_contribution

    pure integer(int64) function find_channel_for_group(channel_offsets, channels, group_index) &
        result(channel_index)
        integer(int64), intent(in) :: channel_offsets(:), channels, group_index
        integer(int64) :: low, high, middle
        channel_index = 0_int64
        if (channels < 1_int64 .or. group_index < 1_int64) return
        low = 1_int64
        high = channels
        do while (low <= high)
            middle = low + (high - low) / 2_int64
            if (channel_offsets(int(middle+1_int64)) < group_index) then
                low = middle + 1_int64
            else if (channel_offsets(int(middle)) >= group_index) then
                high = middle - 1_int64
            else
                channel_index = middle
                return
            end if
        end do
    end function find_channel_for_group

    subroutine read_angular_sparse_segment(file, block_index, segment_index, positions, coefficients, &
        status, message, order_state, structure)
        type(angular_sparse_file), intent(in) :: file
        integer(int64), intent(in) :: block_index, segment_index
        integer(int32), allocatable, intent(out) :: positions(:)
        real(real64), allocatable, intent(out) :: coefficients(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(angular_sparse_order_state), intent(inout), optional :: order_state
        type(angular_sparse_block), intent(in), optional :: structure
        type(angular_sparse_block) :: block
        character(len=:), allocatable :: payload
        integer(int64) :: capacity, segment_count, first_contribution, count, payload_length, &
            segment_start, position_length, aligned_position_length, q, group_index, channel_index, &
            channels, position_value
        integer :: io_status, alloc_status, index
        logical :: ok, check_order

        call check_open_file(file, status, message)
        if (status /= 0) return
        if (block_index < 1_int64 .or. block_index > int(size(file%blocks), int64)) then
            call set_error(status, message, "block index out of range")
            return
        end if
        block = file%blocks(int(block_index))
        capacity = int(file%header%segment_capacity, int64)
        segment_count = sparse_segment_count(file%header%segment_capacity, block%contribution_count)
        if (segment_index < 0_int64 .or. segment_index >= segment_count) then
            call set_error(status, message, "segment index out of range")
            return
        end if
        first_contribution = checked_mul(segment_index, capacity)
        if (first_contribution < 0_int64) then
            call set_error(status, message, "segment contribution offset overflow")
            return
        end if
        first_contribution = checked_add(first_contribution, 1_int64)
        if (first_contribution < 0_int64) then
            call set_error(status, message, "segment contribution offset overflow")
            return
        end if
        count = min(capacity, block%contribution_count - first_contribution + 1_int64)
        if (count <= 0_int64) then
            call set_error(status, message, "empty segment cannot be read")
            return
        end if
        if (.not. checked_segment_length(count, payload_length)) then
            call set_error(status, message, "segment payload length overflow")
            return
        end if
        if (payload_length > int(huge(0), int64)) then
            call set_error(status, message, "segment payload exceeds addressable size")
            return
        end if
        call compute_segment_start(file%header, block, segment_index, segment_start, ok)
        if (.not. ok) then
            call set_error(status, message, "segment start offset overflow")
            return
        end if
        allocate(character(len=int(payload_length)) :: payload)
        read(file%unit, pos=segment_start+1_int64, iostat=io_status) payload
        if (io_status /= 0) then
            call set_error(status, message, "short read in angular segment payload")
            return
        end if
        position_length = 4_int64 * count
        aligned_position_length = align8(position_length)
        if (aligned_position_length > position_length) then
            if (.not. all_zero_chars(payload(int(position_length)+1:int(aligned_position_length)))) then
                call set_error(status, message, "segment padding is not zero")
                return
            end if
        end if
        allocate(positions(int(count)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate segment positions")
            return
        end if
        allocate(coefficients(int(count)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate segment coefficients")
            return
        end if
        do index = 1, int(count)
            positions(index) = get_i32(payload, 4*(index-1)+1)
            coefficients(index) = get_f64(payload, int(aligned_position_length)+8*(index-1)+1)
        end do
        if (present(order_state) .and. file%header%order_kind == 1) then
            check_order = .true.
        else
            check_order = .false.
        end if
        if (present(order_state) .and. check_order .and. .not. present(structure)) then
            call set_error(status, message, "canonical order state requires block structure")
            return
        end if
        if (present(structure)) then
            if (.not. allocated(structure%group_offsets) .or. &
                .not. allocated(structure%channel_offsets)) then
                call set_error(status, message, "block structure directory is not allocated")
                return
            end if
            if (.not. file%layout_only .and. .not. allocated(structure%column_ends)) then
                call set_error(status, message, "block structure column_ends is not allocated")
                return
            end if
            if (int(size(structure%group_offsets, kind=int64), int64) /= block%group_count + 1_int64 .or. &
                int(size(structure%channel_offsets, kind=int64), int64) /= &
                int(file%header%max_multipole_rank, int64) + 3_int64) then
                call set_error(status, message, "block structure directory sizes differ from block metadata")
                return
            end if
        end if
        channels = int(file%header%max_multipole_rank, int64) + 2_int64
        if (check_order) then
            if (order_state%block_index /= block_index) then
                order_state%block_index = block_index
                order_state%next_contribution = first_contribution
                order_state%previous_group = 0_int64
                order_state%previous_channel = 0_int64
                order_state%previous_position = 0_int64
                order_state%started = .false.
            end if
            if (first_contribution /= order_state%next_contribution) then
                call set_error(status, message, "canonical order requires sequential segment reads")
                return
            end if
        end if
        group_index = 0_int64
        channel_index = 0_int64
        index = 0
        do while (index < int(count))
            index = index + 1
            q = first_contribution + int(index-1, int64)
            position_value = int(positions(index), int64)
            if (position_value < 1_int64 .or. position_value > block%sparse_positions) then
                call set_error(status, message, "contribution position outside sparse structure")
                return
            end if
            if (.not. ieee_is_finite(coefficients(index))) then
                call set_error(status, message, "contribution coefficient is not finite")
                return
            end if
            if (present(structure)) then
                if (index == 1) then
                    if (check_order .and. order_state%started) then
                        group_index = order_state%previous_group
                        channel_index = order_state%previous_channel
                        if (group_index < 1_int64 .or. group_index > structure%group_count) then
                            call set_error(status, message, "previous canonical group index invalid")
                            return
                        end if
                        do while (group_index < structure%group_count .and. &
                            q > structure%group_offsets(int(group_index+1_int64)))
                            group_index = group_index + 1_int64
                        end do
                        do while (channel_index < channels .and. &
                            group_index > structure%channel_offsets(int(channel_index+1_int64)))
                            channel_index = channel_index + 1_int64
                        end do
                    else
                        group_index = find_group_for_contribution(structure%group_offsets, &
                            structure%group_count, q)
                        if (group_index < 1_int64) then
                            call set_error(status, message, "contribution does not belong to any group")
                            return
                        end if
                        channel_index = find_channel_for_group(structure%channel_offsets, channels, &
                            group_index)
                        if (channel_index < 1_int64) then
                            call set_error(status, message, "group does not belong to any channel")
                            return
                        end if
                    end if
                else
                    do while (group_index < structure%group_count .and. &
                        q > structure%group_offsets(int(group_index+1_int64)))
                        group_index = group_index + 1_int64
                    end do
                    do while (channel_index < channels .and. &
                        group_index > structure%channel_offsets(int(channel_index+1_int64)))
                        channel_index = channel_index + 1_int64
                    end do
                end if
                if (group_index < 1_int64 .or. group_index > structure%group_count .or. &
                    q <= structure%group_offsets(int(group_index)) .or. &
                    q > structure%group_offsets(int(group_index+1_int64))) then
                    call set_error(status, message, "contribution index inconsistent with group offsets")
                    return
                end if
                if (channel_index < 1_int64 .or. channel_index > channels) then
                    call set_error(status, message, "group index inconsistent with channel offsets")
                    return
                end if
                if (.not. file%layout_only .and. channel_index == 1_int64) then
                    if (sparse_is_diagonal_position(structure, position_value)) then
                        call set_error(status, message, "T contribution on a diagonal position")
                        return
                    end if
                end if
            end if
            if (check_order) then
                if (order_state%started) then
                    if (group_index == order_state%previous_group) then
                        if (position_value < order_state%previous_position) then
                            call set_error(status, message, &
                                "canonical order requires nondecreasing positions within a group")
                            return
                        end if
                    else if (group_index < order_state%previous_group) then
                        call set_error(status, message, "canonical group order is decreasing")
                        return
                    end if
                end if
                order_state%previous_group = group_index
                order_state%previous_channel = channel_index
                order_state%previous_position = position_value
                order_state%started = .true.
                order_state%next_contribution = q + 1_int64
            end if
        end do
    end subroutine read_angular_sparse_segment

    subroutine reset_sparse_order_state(state)
        type(angular_sparse_order_state), intent(out) :: state
        state = angular_sparse_order_state()
    end subroutine reset_sparse_order_state

    subroutine read_angular_sparse_block(file, block_index, block, status, message)
        type(angular_sparse_file), intent(in) :: file
        integer(int64), intent(in) :: block_index
        type(angular_sparse_block), intent(out) :: block
        integer, intent(out) :: status
        character(*), intent(out) :: message
        type(angular_sparse_block) :: local_block
        type(angular_sparse_order_state) :: order_state
        integer(int32), allocatable :: segment_positions(:)
        real(real64), allocatable :: segment_coefficients(:)
        character(len=512) :: text
        integer(int64) :: ncoef, capacity, segment_count, segment_index, q_offset, count
        integer :: alloc_status

        call check_open_file(file, status, message)
        if (status /= 0) return
        if (block_index < 1_int64 .or. block_index > int(size(file%blocks), int64)) then
            call set_error(status, message, "block index out of range")
            return
        end if
        local_block = file%blocks(int(block_index))
        call read_angular_sparse_sparse(file, block_index, local_block%column_ends, &
            local_block%row_indices, status, message)
        if (status /= 0) return
        call read_angular_sparse_directory(file, block_index, local_block%channel_offsets, &
            local_block%group_offsets, local_block%labels, status, message)
        if (status /= 0) return
        ncoef = local_block%contribution_count
        if (ncoef > int(huge(0), int64)) then
            call set_error(status, message, "contribution count exceeds addressable size")
            return
        end if
        allocate(local_block%positions(int(ncoef)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate block positions")
            return
        end if
        allocate(local_block%coefficients(int(ncoef)), stat=alloc_status)
        if (alloc_status /= 0) then
            call set_error(status, message, "cannot allocate block coefficients")
            return
        end if
        if (ncoef > 0_int64) then
            call reset_sparse_order_state(order_state)
            capacity = int(file%header%segment_capacity, int64)
            segment_count = sparse_segment_count(file%header%segment_capacity, ncoef)
            q_offset = 0_int64
            do segment_index = 0_int64, segment_count - 1_int64
                count = min(capacity, ncoef - q_offset)
                call read_angular_sparse_segment(file, block_index, segment_index, &
                    segment_positions, segment_coefficients, status, message, &
                    order_state=order_state, structure=local_block)
                if (status /= 0) return
                local_block%positions(int(q_offset)+1:int(q_offset+count)) = segment_positions
                local_block%coefficients(int(q_offset)+1:int(q_offset+count)) = segment_coefficients
                q_offset = q_offset + count
                deallocate(segment_positions, segment_coefficients)
            end do
            call validate_payload_arrays(file%header, local_block, file%layout_only, text)
            if (len_trim(text) /= 0) then
                call set_error(status, message, "block "//trim(int_to_text(int(block_index)))//": "//trim(text))
                return
            end if
        end if
        block = local_block
    end subroutine read_angular_sparse_block

    subroutine read_angular_sparse_file(path, header, blocks, status, message, verify_payload, &
        allow_layout_fixture)
        character(*), intent(in) :: path
        type(angular_sparse_header), intent(out) :: header
        type(angular_sparse_block), allocatable, intent(out) :: blocks(:)
        integer, intent(out) :: status
        character(*), intent(out) :: message
        logical, intent(in), optional :: verify_payload
        logical, intent(in), optional :: allow_layout_fixture
        type(angular_sparse_file) :: file
        integer(int64) :: block_index
        logical :: verify_all, allow_layout

        status = 0
        message = ""
        verify_all = .true.
        if (present(verify_payload)) verify_all = verify_payload
        allow_layout = .false.
        if (present(allow_layout_fixture)) allow_layout = allow_layout_fixture
        call open_angular_sparse_file(path, file, status, message, allow_layout)
        if (status /= 0) return
        header = file%header
        if (.not. verify_all) then
            allocate(blocks(size(file%blocks)))
            blocks = file%blocks
            call close_angular_sparse_file(file, status, message)
            return
        end if
        allocate(blocks(size(file%blocks)))
        do block_index = 1_int64, int(size(file%blocks), int64)
            call read_angular_sparse_block(file, block_index, blocks(int(block_index)), status, message)
            if (status /= 0) then
                call abort_open(file)
                return
            end if
        end do
        call close_angular_sparse_file(file, status, message)
    end subroutine read_angular_sparse_file

    pure function int_to_text(value) result(text)
        integer, intent(in) :: value
        character(len=32) :: text
        write(text, '(i0)') value
    end function int_to_text

end module angular_sparse_storage
