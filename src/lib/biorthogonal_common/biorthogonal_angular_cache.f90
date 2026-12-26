! Validate completed biorthogonal angular caches. MPI callers use a private file per rank.
module biorthogonal_angular_cache
    use input_error_handling, only: fail_file_io
    use iso_fortran_env, only: int32, int64, real64
    use binary_stream_writer, only: stream_writer, stream_error, require_stream
    use binary_stream_codec, only: check_native_input, checked_align8
    use binary_stream_publish, only: clean_staging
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
    public :: cache_output, cache_offsets, start_cache_block, fail_cache_output
    type(stream_writer) :: cache_output
    integer(int64), allocatable :: cache_offsets(:,:)
    character(8), parameter :: stream_magic = "BIO-COLS"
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

    function header_fields(key) result(fields)
        type(angular_cache_key), intent(in) :: key
        integer(int32) :: fields(11)
        fields = [key%side, key%order_codes, key%radix, key%dimensions, &
            transition_block_count, kappa_group_count, key%selection_count]
    end function

    ! Only use trusted local extents, even when probing a corrupt stream.
    logical function read_header(unit,key) result(valid)
        integer, intent(in) :: unit
        type(angular_cache_key), intent(in) :: key
        character(8) :: magic
        integer :: pad
        type(stream_error) :: error
        character(64) :: basis
        integer(int32) :: fields(11), groups(kappa_group_count), selection(max(0,key%selection_count))
        integer :: status

        valid = .false.
        call check_native_input(unit,error)
        if (error%code /= 0) call fail_file_io(error%operation,error%code,error%message)
        read(unit,pos=1,iostat=status) magic
        if (status /= 0) return
        if (magic /= stream_magic) return
        read(unit,iostat=status) basis,fields
        if (status /= 0) return
        if (any(fields /= header_fields(key)) .or. basis /= key%basis) return
        read(unit,iostat=status) groups,selection
        if (status /= 0) return
        if (mod(size(fields)+size(groups)+size(selection),2) /= 0) then
            read(unit,iostat=status) pad
            if (status /= 0) return
            if (pad /= 0) return
        end if
        valid = all(groups == key%groups(:size(groups))) .and. all(selection == key%selection(:size(selection)))
    end function

    ! Check every group before reuse. Invalid later blocks must not leave a partially transformed state.
    logical function valid_transfers(unit, generation) result(valid)
        use ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: unit
        integer(int64), intent(out) :: generation(2)
        integer(int64) :: file_bytes, completion_size, cursor
        integer :: status, block_index, group, rows, previous, last_label, p, q, pad
        integer(int64) :: i, last_offset, offset, records, pairs, stored_rows, directory
        integer(int64), allocatable :: offsets(:,:)
        integer(int32) :: label, bra(4096), ket(4096)
        integer :: n
        real(real64) :: weight(4096)

        valid = .false.
        inquire(unit=unit,size=file_bytes,iostat=status)
        if (status /= 0) return
        directory = file_bytes-footer_bytes-8_int64*(1+kappa_group_count)*transition_block_count
        if (directory < 0 .or. mod(directory,8_int64) /= 0) return
        allocate(offsets(0:kappa_group_count,transition_block_count),stat=status)
        if (status /= 0) call fail_file_io("Allocate BIO-COLS index",status,"Insufficient storage")
        inquire(unit=unit,pos=cursor,iostat=status)
        if (status /= 0) return
        read(unit,pos=directory+1,iostat=status) offsets, generation, completion_size
        if (status /= 0) return
        if (completion_size /= file_bytes) return
        read(unit,pos=cursor,iostat=status)
        if (status /= 0) return
        previous = 0
        do block_index = 1,transition_block_count
            rows = cumulative_csf_counts(block_index)-previous
            previous = cumulative_csf_counts(block_index)
            inquire(unit=unit,pos=cursor,iostat=status)
            if (status /= 0) return
            if (offsets(0,block_index) /= cursor-1) return
            read(unit,iostat=status) stored_rows
            if (status /= 0) return
            if (stored_rows /= rows) return
            do group = 1,kappa_group_count
                inquire(unit=unit,pos=cursor,iostat=status)
                if (status /= 0) return
                if (offsets(group,block_index) /= cursor-1) return
                read(unit,iostat=status) pairs, records
                if (status /= 0) return
                if (pairs < 0 .or. pairs > orbital_count*(orbital_count-1)) return
                if (records < pairs .or. (pairs == 0 .neqv. records == 0)) return
                if (int(records,int64) > int(rows,int64)*(rows-1)) return
                inquire(unit=unit,pos=cursor,iostat=status)
                if (status /= 0) return
                if (records > (directory-(cursor-1)-checked_align8(4*pairs)-8*(pairs+1))/16) return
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
                if (mod(pairs,2_int64) /= 0) then
                    read(unit,iostat=status) pad
                    if (status /= 0) return
                    if (pad /= 0) return
                end if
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
                inquire(unit=unit,pos=cursor,iostat=status)
                if (status /= 0) return
                i = 0
                do while (i < records)
                    n = int(min(size(bra,kind=int64),records-i))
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
        inquire(unit=unit,pos=cursor,iostat=status)
        if (status == 0) valid = cursor-1 == directory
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
        inquire(file=path,exist=exists,iostat=status,iomsg=message)
        if (status /= 0) call fail_file_io("Probe "//path,status,message)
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
            close(unit,iostat=status,iomsg=message)
            if (status /= 0) call fail_file_io("Close "//path,status,message)
            write(error_unit,*) rank_prefix(key%dimensions(4), key%dimensions(3))// &
                "Rebuilding incompatible or incomplete angular cache: ", path
        end if
    end subroutine probe_cache_file

    ! Announce a hit only after the communicator has agreed on a single generation.
    subroutine open_cache_file(path, key, save_cache, unit, available)
        use iso_fortran_env, only: output_unit
        character(*), intent(in) :: path
        type(angular_cache_key), intent(in) :: key
        logical, intent(in) :: save_cache, available
        integer, intent(inout) :: unit
        integer :: status
        type(stream_error) :: error
        if (available) then
            if (save_cache) call clean_staging(path,".part.cols",error)
            if (error%code /= 0) call fail_file_io(error%operation,error%code,error%message)
            if (.not.read_header(unit,key)) call fail_file_io("BIO-COLS changed during reuse",1,path)
            call write_line(output_unit, rank_prefix(key%dimensions(4), key%dimensions(3))// &
                "Angular data read from file: "//path)
            return
        end if
        if (save_cache) then
            call cache_output%open_staged(path,fixed_suffix=".part.cols")
        else
            call cache_output%open_scratch()
        end if
        call require_stream(cache_output)
        unit = cache_output%handle()
        allocate(cache_offsets(0:kappa_group_count,transition_block_count),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate BIO-COLS index",status)
        call cache_output%append(stream_magic)
        call cache_output%append(key%basis)
        call cache_output%append(header_fields(key))
        call cache_output%append(key%groups(:kappa_group_count))
        call cache_output%append(key%selection(:max(0,key%selection_count)))
        call cache_output%pad_align8()
        call cache_output%flush_buffer()
        call require_stream(cache_output)
        call check_native_input(unit,error)
        if (error%code /= 0) call fail_cache_output(error%message,error%code)
        if (.not.read_header(unit,key)) call fail_cache_output("Invalid staged BIO-COLS header")
    end subroutine

    subroutine fail_cache_output(message,status)
        character(*), intent(in) :: message
        integer, optional, intent(in) :: status
        call cache_output%fail("BIO-COLS",message,status)
        call require_stream(cache_output)
    end subroutine

    subroutine start_cache_block(block_index,rows)
        integer, intent(in) :: block_index,rows
        cache_offsets(0,block_index) = cache_output%tell()
        call cache_output%append(int(rows,int64))
        call require_stream(cache_output)
    end subroutine

    subroutine finish_cache_file(unit,key)
        integer, intent(inout) :: unit
        type(angular_cache_key), intent(in) :: key
        integer :: block_index
        integer(int64) :: bytes

        do block_index=1,transition_block_count
            call cache_output%append(cache_offsets(:,block_index))
        end do
        deallocate(cache_offsets)
        bytes = cache_output%tell()+footer_bytes
        call cache_output%append(key%generation)
        call cache_output%append(bytes)
        call cache_output%finish_for_read(unit)
        call require_stream(cache_output)
        if (.not.read_header(unit,key)) call fail_file_io("Reopen BIO-COLS",1,"Invalid header")
    end subroutine
end module biorthogonal_angular_cache
