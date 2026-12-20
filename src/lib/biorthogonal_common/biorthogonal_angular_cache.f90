! Validate completed biorthogonal angular caches. MPI callers use a private file per rank.
module biorthogonal_angular_cache
    use input_error_handling, only: fail_file_io
    use iso_fortran_env, only: int8, int32, int64, real64, file_storage_size
    use iso_c_binding, only: c_int, c_null_char
    use state_file_services, only: lock_state_files, unlock_state_files
    use posix_services, only: publish_receipt
    use grasp_parameters, only: orbital_index_radix
    use biorthogonal_orbital_order, only: initial_orbital_order_code, final_orbital_order_code
    use transition_basis_blocks, only: transition_block_count, cumulative_csf_counts
    use terminal_output, only: write_line, rank_prefix
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use biorthogonal_subshell_layout, only: kappa_by_group, kappa_group_count, max_biorthogonal_kappa_groups
    use biorthogonal_transition_selection, only: restrict_j_symmetries_flag, selected_initial_two_j_plus_one, &
        selected_final_two_j_plus_one, selected_initial_j_count, selected_final_j_count
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa
    implicit none (type, external)
    private
    public :: angular_cache_key, current_cache_key, probe_cache_file, open_cache_file, finish_cache_file

    ! One private cache is open at a time. Scratch units have no publication path.
    character(:), allocatable :: staging_path, cache_path

    integer(c_int) :: writer_lock = -1
    character(4), parameter :: layout = "COLS"
    character(8), parameter :: stream_magic = "BIO-TRAN"
    integer(int32), parameter :: byte_order = int(z'01020304',int32)
    integer(int64), parameter :: footer_bytes = 24_int64

    ! Serialize fields explicitly, never the in-memory representation of this type.
    type :: angular_cache_key
        integer :: side, order_codes(2), radix
        character(64) :: basis
        integer :: dimensions(4), groups(max_biorthogonal_kappa_groups), selection(size(selected_initial_two_j_plus_one)), &
            selection_count
        integer(int64) :: generation(2) = 0_int64
    end type

contains
    function current_cache_key(side, ranks, rank) result(key)
        integer, intent(in) :: side, ranks, rank
        type(angular_cache_key) :: key

        call check_stream_encoding()
        key%side = side
        key%order_codes = [initial_orbital_order_code, final_orbital_order_code]
        key%radix = orbital_index_radix
        key%basis = loaded_csf_basis_id
        key%dimensions = [csf_count, orbital_count, ranks, rank]
        key%groups = kappa_by_group
        key%selection = 0
        ! A selection count of -1 represents all symmetries.
        key%selection_count = -1
        if (restrict_j_symmetries_flag == 0) return
        if (side == 1) then
            key%selection_count = selected_initial_j_count
            key%selection(:selected_initial_j_count) = selected_initial_two_j_plus_one(:selected_initial_j_count)
        else
            key%selection_count = selected_final_j_count
            key%selection(:selected_final_j_count) = selected_final_two_j_plus_one(:selected_final_j_count)
        end if
    end function current_cache_key

    subroutine check_stream_encoding()
        use ieee_arithmetic, only: ieee_support_datatype
        if (file_storage_size /= 8 .or. kind(0) /= int32 .or. storage_size('a') /= 8 .or. &
            .not.ieee_support_datatype(0.0_real64) .or. &
            any(transfer(byte_order,[0_int8]) /= [4_int8,3_int8,2_int8,1_int8])) &
            error stop "BIO-TRAN requires little-endian int32 and IEEE binary64"
    end subroutine

    function header_fields(key) result(fields)
        type(angular_cache_key), intent(in) :: key
        integer(int32) :: fields(12)
        fields = [byte_order, key%side, key%order_codes, key%radix, key%dimensions, &
            transition_block_count, kappa_group_count, key%selection_count]
    end function

    ! Only use trusted local extents, even when probing a corrupt stream.
    logical function read_header(unit,key) result(valid)
        integer, intent(in) :: unit
        type(angular_cache_key), intent(in) :: key
        character(8) :: magic
        character(4) :: stored_layout
        integer(int8) :: marker(4)
        character(64) :: basis
        integer(int32) :: fields(12), groups(kappa_group_count), selection(max(0,key%selection_count))
        integer :: status

        valid = .false.
        read(unit,pos=1,iostat=status) magic
        if (status /= 0) return
        if (magic /= stream_magic) return
        read(unit,iostat=status) marker,fields(2:),basis
        if (status /= 0) return
        fields(1) = transfer(marker,0_int32)
        if (any(fields /= header_fields(key)) .or. basis /= key%basis) return
        read(unit,iostat=status) groups,selection,stored_layout
        if (status /= 0) return
        if (stored_layout /= layout) return
        valid = all(groups == key%groups(:size(groups))) .and. all(selection == key%selection(:size(selection)))
    end function

    ! Check every group before reuse. Invalid later blocks must not leave a partially transformed state.
    logical function valid_transfers(unit, generation) result(valid)
        use ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: unit
        integer(int64), intent(out) :: generation(2)
        integer(int64) :: file_bytes, completion_size, cursor
        integer :: status, block_index, group, rows, previous, i, last_label, last_offset, p, q
        integer(int32) :: stored_rows, pairs, records, label, offset, bra(4096), ket(4096)
        integer :: n
        real(real64) :: weight(4096)

        valid = .false.
        inquire(unit=unit,size=file_bytes,iostat=status)
        if (status /= 0) return
        previous = 0
        do block_index = 1,transition_block_count
            rows = cumulative_csf_counts(block_index)-previous
            previous = cumulative_csf_counts(block_index)
            read(unit,iostat=status) stored_rows
            if (status /= 0) return
            if (stored_rows /= rows) return
            do group = 1,kappa_group_count
                read(unit,iostat=status) pairs, records
                if (status /= 0) return
                if (pairs < 0 .or. pairs > orbital_count*(orbital_count-1)) return
                if (records < pairs .or. (pairs == 0 .neqv. records == 0)) return
                if (int(records,int64) > int(rows,int64)*(rows-1)) return
                inquire(unit=unit,pos=cursor,iostat=status)
                if (status /= 0) return
                if (4_int64 + 8_int64*pairs + 16_int64*records > file_bytes-footer_bytes-(cursor-1)) return
                last_label = 0
                do i = 1,pairs
                    read(unit,iostat=status) label
                    if (status /= 0) return
                    if (label <= last_label) return
                    p = label/orbital_index_radix
                    q = mod(label,orbital_index_radix)
                    if (p == q .or. min(p,q) < 1 .or. max(p,q) > orbital_count) return
                    if (any(orbital_kappa([p,q]) /= kappa_by_group(group))) return
                    last_label = label
                end do
                read(unit,iostat=status) last_offset
                if (status /= 0) return
                if (last_offset /= 0) return
                do i = 1,pairs
                    read(unit,iostat=status) offset
                    if (status /= 0) return
                    if (offset <= last_offset .or. offset > records) return
                    last_offset = offset
                end do
                if (last_offset /= records .or. records == huge(records)) return
                inquire(unit=unit,pos=cursor)
                i = 0
                do while (i < records)
                    n = min(size(bra),records-i)
                    read(unit,pos=cursor+4_int64*i,iostat=status) bra(:n)
                    if (status /= 0) return
                    read(unit,pos=cursor+4_int64*records+4_int64*i,iostat=status) ket(:n)
                    if (status /= 0) return
                    if (any(bra(:n)==ket(:n)) .or. any(min(bra(:n),ket(:n)) < 1) .or. &
                        any(max(bra(:n),ket(:n)) > rows)) return
                    read(unit,pos=cursor+8_int64*records+8_int64*i,iostat=status) weight(:n)
                    if (status /= 0) return
                    if (.not.all(ieee_is_finite(weight(:n)))) return
                    i = i+n
                end do
            end do
        end do
        read(unit,iostat=status) generation,completion_size
        if (status /= 0) return
        inquire(unit=unit,pos=cursor,iostat=status)
        if (status == 0) valid = cursor-1 == file_bytes .and. completion_size == file_bytes
    end function

    subroutine probe_cache_file(path, key, unit, available)
        use iso_fortran_env, only: error_unit
        character(*), intent(in) :: path
        type(angular_cache_key), intent(inout) :: key
        integer, intent(out) :: unit
        logical, intent(out) :: available
        integer(int64) :: generation(2)
        logical :: exists
        integer :: status
        character(512) :: message

        available = .false.
        inquire(file=path, exist=exists)
        if (exists) then
            ! Open failures are distinct from an incompatible or incomplete payload.
            open(newunit=unit, file=path, status="old", action="read", form="unformatted", access="stream", &
                iostat=status, iomsg=message)
            if (status /= 0) call fail_file_io("Opening "//path,status,message)
            available = read_header(unit,key)
            if (available) available = valid_transfers(unit,generation)
            if (available .and. key%dimensions(3) > 1) available = any(generation /= 0_int64)
            if (available) then
                key%generation = generation
                return
            end if
            close(unit)
            write(error_unit,*) rank_prefix(key%dimensions(4), key%dimensions(3))// &
                "Rebuilding incompatible or incomplete angular cache: ", path
        end if
    end subroutine probe_cache_file

    ! Announce a hit only after the communicator has agreed on a single generation.
    subroutine open_cache_file(path, key, save_cache, unit, available)
        use input_error_handling, only: open_required_file
        use iso_fortran_env, only: output_unit
        character(*), intent(in) :: path
        type(angular_cache_key), intent(in) :: key
        logical, intent(in) :: save_cache, available
        integer, intent(inout) :: unit
        logical :: orphan
        integer :: stale, status
        character(512) :: message

        ! Lock only this shard, after generation agreement and outside MPI collectives.
        ! Only the reserved staging name is ours; never glob older writers' timestamped files.
        if (save_cache) then
            inquire(file=path//".part.cols",exist=orphan)
            if (orphan .or. .not.available) then
                writer_lock = lock_state_files(path//".lock"//c_null_char,1_c_int)
                if (writer_lock < 0) call fail_file_io("Locking "//path,0,"Cannot lock cache shard")
                inquire(file=path//".part.cols",exist=orphan)
                if (orphan) then
                    open(newunit=stale,file=path//".part.cols",status="old",access="stream",form="unformatted", &
                        action="read",iostat=status,iomsg=message)
                    if (status /= 0) call fail_file_io("Opening interrupted cache "//path,status,message)
                    close(stale,status="delete",iostat=status,iomsg=message)
                    if (status /= 0) call fail_file_io("Removing interrupted cache "//path,status,message)
                end if
                if (available) call unlock_state_files(writer_lock)
            end if
        end if
        if (available) then
            if (.not.read_header(unit,key)) error stop "BIO-TRAN cache changed during reuse"
            call write_line(output_unit, rank_prefix(key%dimensions(4), key%dimensions(3))// &
                "Angular data read from file: "//path)
            return
        end if
        if (save_cache) then
            cache_path = path
            staging_path = path//".part.cols"
            call open_required_file(unit, staging_path, action="readwrite", status="new", form="unformatted", &
                access="stream")
        else
            block
                use input_error_handling, only: fail_file_io
                integer :: file_status
                character(512) :: file_message
                open(newunit=unit,status="scratch",form="unformatted",access="stream", &
                    action="readwrite", iostat=file_status, iomsg=file_message)
                if (file_status /= 0) call fail_file_io("Opening scratch file", file_status, file_message)
            end block
        end if
        write(unit) stream_magic,header_fields(key),key%basis,key%groups(:kappa_group_count), &
            key%selection(:max(0,key%selection_count)),layout
        ! Reject runtime byte swapping before a staging file can be published.
        if (.not.read_header(unit,key)) error stop "BIO-TRAN requires native little-endian stream I/O"
    end subroutine open_cache_file

    subroutine finish_cache_file(unit, key)
        use input_error_handling, only: open_required_file
        integer, intent(inout) :: unit
        integer :: record_status
        character(512) :: record_message
        type(angular_cache_key), intent(in) :: key
        integer(int64) :: cursor

        inquire(unit=unit,pos=cursor)
        write(unit, iostat=record_status, iomsg=record_message) key%generation, cursor-1+footer_bytes
        if (record_status /= 0) &
            call fail_file_io("Writing angular cache completion record", record_status, record_message)
        if (allocated(staging_path)) then
            call publish_receipt(unit, staging_path, cache_path)
            call open_required_file(unit, cache_path, action="read", status="old", form="unformatted", access="stream")
            deallocate(staging_path,cache_path)
            call unlock_state_files(writer_lock)
        end if
        if (.not.read_header(unit,key)) error stop "Cannot read newly written BIO-TRAN header"
    end subroutine finish_cache_file
end module biorthogonal_angular_cache
