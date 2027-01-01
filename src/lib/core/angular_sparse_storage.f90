! ANG-CSFS windowed angular shards. The header selects the position width.
module angular_sparse_storage
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use angular_screening, only: angular_file_cutoff, current_convention => angular_convention
    use binary_stream_codec, only: put_i32, put_i64, put_f64, get_i32, get_i64, get_f64, &
        checked_add, checked_mul
    implicit none (type, external)
    private

    public :: sparse_header_bytes, sparse_block_entry_bytes
    public :: sparse_footer_bytes, sparse_max_segment_capacity
    public :: sparse_magic, sparse_footer_magic, sparse_max_local_position
    public :: sparse_interaction_diagonal_only, sparse_interaction_first_order
    public :: angular_sparse_header, angular_sparse_block, angular_sparse_file
    public :: open_angular_sparse_file, close_angular_sparse_file
    public :: sparse_is_diagonal_position, sparse_position_column
    public :: build_header_bytes, build_block_entry_bytes, put_i32, put_i64
    public :: validate_block_metadata, validate_header_metadata, validate_t_label, validate_v_label, window_width
    integer, parameter, public :: window_order_base = 100
    integer, parameter, public :: default_window_power = 20
    ! Slots and canonical indices are positive int32. Leave room for the
    ! one-past-end cursor even when a block uses wide window directories.
    integer, parameter, public :: window_max_groups = huge(0_int32)-1

    integer, parameter :: sparse_header_bytes = 184
    integer, parameter :: sparse_block_entry_bytes = 88
    integer, parameter :: sparse_footer_bytes = 24
    integer, parameter :: sparse_max_segment_capacity = 65536
    integer, parameter :: sparse_interaction_diagonal_only = 1
    integer, parameter :: sparse_interaction_first_order = 2
    integer(int64), parameter :: sparse_max_local_position = 2147483646_int64
    character(len=*), parameter :: sparse_magic = "ANG-CSFS"
    character(len=*), parameter :: sparse_footer_magic = "ANG-DONE"

    type :: angular_sparse_header
        integer(int32) :: header_size = sparse_header_bytes
        integer(int32) :: block_entry_size = sparse_block_entry_bytes
        integer(int32) :: segment_capacity = sparse_max_segment_capacity
        integer(int32) :: order_kind = window_order_base + default_window_power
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
        character(64) :: basis_sha256 = ''
        integer(int64) :: block_table_start = sparse_header_bytes
        integer(int64) :: footer_start = 0
        real(real64) :: cutoff = angular_file_cutoff
        integer(int32) :: interaction_flags = 0
        integer(int32) :: angular_convention = current_convention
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
        integer(int64), allocatable :: channel_offsets(:)
        integer(int32), allocatable :: labels(:), canonical_index(:)
    end type angular_sparse_block

    type :: angular_sparse_file
        integer :: unit = -1
        type(angular_sparse_header) :: header
        type(angular_sparse_block), allocatable :: blocks(:)
        integer(int64) :: file_size = 0
    end type angular_sparse_file

contains

    pure integer function window_width(header) result(width)
        type(angular_sparse_header), intent(in) :: header
        width = 0
        if (header%order_kind > window_order_base .and. header%order_kind <= window_order_base+23) &
            width = shiftl(1,header%order_kind-window_order_base)
    end function

    pure integer(int64) function align8(value) result(aligned)
        integer(int64), intent(in) :: value
        aligned = iand(value + 7_int64, not(7_int64))
    end function align8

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

    subroutine validate_header_metadata(header, text)
        type(angular_sparse_header), intent(in) :: header
        character(*), intent(out) :: text
        integer(int64) :: core_electrons
        text = ""
        if (verify(header%basis_sha256,"0123456789abcdef") /= 0) then
            text = "invalid CSF basis SHA-256"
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
        if (window_width(header) == 0) then
            text = "Unsupported angular layout. Regenerate windowed shards with spin-angular."
            if (header%order_kind == 1) &
                text = "Global CSC is no longer supported. Regenerate with spin-angular without LBL reuse."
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
        if (header%max_multipole_rank < 1 .or. mod(header%max_multipole_rank, 2) == 0) then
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
        if (header%angular_convention /= current_convention) then
            text = "unsupported angular_convention"
            return
        end if
        ! A comparison with NaN can trap before the invalid input is reported.
        if (.not. ieee_is_finite(header%cutoff)) then
            text = "cutoff must be finite and nonnegative"
            return
        end if
        if (transfer(header%cutoff,0_int64) /= transfer(angular_file_cutoff,0_int64)) then
            text = "Incompatible rank, dimensions, radix or cutoff: unexpected angular cutoff"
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
        if (block%group_count > window_max_groups) then
            text = "window dictionary exceeds int32 index capacity"
            return
        end if
        if ((block%group_count == 0_int64) .neqv. (block%contribution_count == 0_int64)) then
            text = "group and contribution counts must both be zero or both positive"
            return
        end if
    end subroutine validate_block_metadata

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

    subroutine build_header_bytes(header, bytes)
        type(angular_sparse_header), intent(in) :: header
        character(len=:), allocatable, intent(out) :: bytes
        bytes = sparse_magic // header%basis_sha256 // &
            put_i32(header%header_size) // put_i32(header%block_entry_size) // put_i32(header%segment_capacity) // &
            put_i32(header%order_kind) // put_i32(header%rank) // put_i32(header%rank_count) // &
            put_i32(header%orbital_radix) // put_i32(header%max_multipole_rank) // &
            put_i64(header%generation) // put_i64(header%block_count) // put_i64(header%csf_count) // &
            put_i64(header%orbital_count) // put_i64(header%electron_count) // put_i64(header%core_subshell_count) // &
            put_i64(header%block_table_start) // &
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
            put_i64(data_offset) // put_i64(directory_offset) // put_i64(block_end)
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
        block%data_offset = get_i64(entry, 65)
        block%directory_offset = get_i64(entry, 73)
        block%block_end = get_i64(entry, 81)
    end subroutine decode_block_entry

    ! ---- writer ----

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

    subroutine open_angular_sparse_file(path, file, status, message)
        character(*), intent(in) :: path
        type(angular_sparse_file), intent(out) :: file
        integer, intent(out) :: status
        character(*), intent(out) :: message
        integer :: unit, io_status, block_index, array_status
        integer(int64) :: file_size, block_count, channels, expected_offset, sparse_length, &
            directory_length, data_length, expected_footer_start, table_length, csf_sum, &
            stored_footer_length, stored_generation, expected_data, &
            expected_block_end
        character(len=:), allocatable :: header_bytes, table_bytes, footer_bytes, entry_bytes
        character(len=512) :: text

        status = 0
        message = ""
        file%unit = -1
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
        file%header%basis_sha256 = header_bytes(9:72)
        file%header%header_size = get_i32(header_bytes, 73)
        file%header%block_entry_size = get_i32(header_bytes, 77)
        file%header%segment_capacity = get_i32(header_bytes, 81)
        file%header%order_kind = get_i32(header_bytes, 85)
        file%header%rank = get_i32(header_bytes, 89)
        file%header%rank_count = get_i32(header_bytes, 93)
        file%header%orbital_radix = get_i32(header_bytes, 97)
        file%header%max_multipole_rank = get_i32(header_bytes, 101)
        file%header%generation = get_i64(header_bytes, 105)
        file%header%block_count = get_i64(header_bytes, 113)
        file%header%csf_count = get_i64(header_bytes, 121)
        file%header%orbital_count = get_i64(header_bytes, 129)
        file%header%electron_count = get_i64(header_bytes, 137)
        file%header%core_subshell_count = get_i64(header_bytes, 145)
        file%header%block_table_start = get_i64(header_bytes, 153)
        file%header%footer_start = get_i64(header_bytes, 161)
        file%header%cutoff = get_f64(header_bytes, 169)
        file%header%interaction_flags = get_i32(header_bytes, 177)
        file%header%angular_convention = get_i32(header_bytes, 181)
        call validate_header_metadata(file%header, text)
        if (len_trim(text) /= 0) then
            call set_error(status, message, "header: "//trim(text))
            call abort_open(file)
            return
        end if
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
            ! Only column ends precede the windows. Rows travel with their window.
            associate(b=>file%blocks(block_index))
                expected_data = checked_add(expected_offset,align8(4*(b%local_columns+1)))
                if (expected_data < 0 .or. b%data_offset /= expected_data .or. &
                    b%directory_offset < b%data_offset .or. b%directory_offset > expected_footer_start .or. &
                    channels > 69) then
                    call set_error(status,message,"invalid window block extent")
                    call abort_open(file)
                    return
                end if
                sparse_length = 4*b%sparse_positions+16*((b%sparse_positions+window_width(file%header)-1) / &
                    window_width(file%header))
                data_length = b%directory_offset-b%data_offset
                if (data_length < sparse_length .or. b%contribution_count > (data_length-sparse_length)/11 .or. &
                    mod(data_length,8_int64) /= 0 .or. (b%local_columns == 0 .and. data_length /= 0)) then
                    call set_error(status,message,"inconsistent window dimensions")
                    call abort_open(file)
                    return
                end if
                directory_length = 8*(channels+1+b%group_count)
            end associate
            expected_block_end = checked_add(file%blocks(block_index)%directory_offset, directory_length)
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

    pure function int_to_text(value) result(text)
        integer, intent(in) :: value
        character(len=32) :: text
        write(text, '(i0)') value
    end function int_to_text

end module angular_sparse_storage
