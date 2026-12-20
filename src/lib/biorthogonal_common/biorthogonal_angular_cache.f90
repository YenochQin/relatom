! Validate completed biorthogonal angular caches. MPI callers use a private file per rank.
module biorthogonal_angular_cache
    use input_error_handling, only: fail_file_io
    use iso_fortran_env, only: int64, real64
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

    ! The trailing record identifies the basis, process layout, kappa groups and selected symmetries.
    type :: angular_cache_key
        character(8) :: signature = "BIOTR003"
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

    ! Check every group before reuse. Invalid later blocks must not leave a partially transformed state.
    logical function valid_transfers(unit, key) result(valid)
        use ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: unit
        type(angular_cache_key), intent(in) :: key
        integer :: status, header(3), block_index, group, rows, previous, pairs, records
        integer :: i, label, last_label, offset, last_offset, p, q, bra, ket
        real(real64) :: weight
        character(8) :: signature

        valid = .false.
        rewind(unit,iostat=status)
        if (status /= 0) return
        previous = 0
        do block_index = 1,transition_block_count
            rows = cumulative_csf_counts(block_index)-previous
            previous = cumulative_csf_counts(block_index)
            read(unit,iostat=status) header
            if (status /= 0) return
            if (any(header /= [csf_count, orbital_count, kappa_group_count])) return
            do group = 1,kappa_group_count
                read(unit,iostat=status) pairs, records
                if (status /= 0) return
                if (pairs < 0 .or. records < pairs .or. (pairs == 0 .neqv. records == 0)) return
                if (int(records,int64) > int(rows,int64)*(rows-1)) return
                last_label = 0
                last_offset = 0
                do i = 1,pairs
                    read(unit,iostat=status) label, offset
                    if (status /= 0) return
                    if (label <= last_label .or. offset <= last_offset .or. offset > records) return
                    p = label/orbital_index_radix
                    q = mod(label,orbital_index_radix)
                    if (p == q .or. min(p,q) < 1 .or. max(p,q) > orbital_count) return
                    if (any(orbital_kappa([p,q]) /= kappa_by_group(group))) return
                    last_label = label
                    last_offset = offset
                end do
                if (last_offset /= records) return
                do i = 1,records
                    read(unit,iostat=status) weight, bra, ket
                    if (status /= 0) return
                    if (bra == ket .or. min(bra,ket) < 1 .or. max(bra,ket) > rows) return
                    if (.not.ieee_is_finite(weight)) return
                end do
            end do
        end do
        read(unit,iostat=status) signature
        if (status == 0) valid = signature == key%signature
    end function

    subroutine probe_cache_file(path, key, unit, available)
        use iso_fortran_env, only: error_unit
        character(*), intent(in) :: path
        type(angular_cache_key), intent(inout) :: key
        integer, intent(out) :: unit
        logical, intent(out) :: available
        type(angular_cache_key) :: stored
        logical :: exists
        integer :: status
        character(512) :: message

        available = .false.
        inquire(file=path, exist=exists)
        if (exists) then
            ! Open failures are distinct from an incompatible or incomplete payload.
            open(newunit=unit, file=path, status="old", action="read", form="unformatted", position="append", &
                iostat=status, iomsg=message)
            if (status /= 0) call fail_file_io("Opening "//path,status,message)
            backspace(unit, iostat=status)
            if (status == 0) read(unit, iostat=status) stored
            if (status == 0) then
                available = stored%signature == key%signature .and. stored%basis == key%basis .and. &
                    stored%side == key%side .and. all(stored%order_codes == key%order_codes) .and. stored%radix == key%radix .and. &
                    all(stored%dimensions == key%dimensions) .and. all(stored%groups == key%groups) .and. &
                    stored%selection_count == key%selection_count .and. all(stored%selection == key%selection)
            end if
            if (available .and. key%dimensions(3) > 1) available = any(stored%generation /= 0_int64)
            if (available) available = valid_transfers(unit,key)
            if (available) then
                rewind(unit, iostat=status)
                available = status == 0
            end if
            if (available) then
                key%generation = stored%generation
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
        integer(int64) :: ticks
        character(32) :: suffix

        if (available) then
            call write_line(output_unit, rank_prefix(key%dimensions(4), key%dimensions(3))// &
                "Angular data read from file: "//path)
            return
        end if
        if (save_cache) then
            call system_clock(ticks)
            write(suffix,"(i0)") ticks
            cache_path = path
            staging_path = path//".part."//trim(suffix)
            call open_required_file(unit, staging_path, action="readwrite", status="new", form="unformatted")
        else
            block
                use input_error_handling, only: fail_file_io
                integer :: file_status
                character(512) :: file_message
                open(newunit=unit,status="scratch",form="unformatted", &
                    action="readwrite", iostat=file_status, iomsg=file_message)
                if (file_status /= 0) call fail_file_io("Opening scratch file", file_status, file_message)
            end block
        end if
    end subroutine open_cache_file

    subroutine finish_cache_file(unit, key)
        use input_error_handling, only: open_required_file
        integer, intent(inout) :: unit
        integer :: record_status
        character(512) :: record_message
        type(angular_cache_key), intent(in) :: key
        ! Append the key after all coefficient blocks have been written.
        write(unit, iostat=record_status, iomsg=record_message) key
        if (record_status /= 0) &
            call fail_file_io("Writing angular cache completion record", record_status, record_message)
        if (allocated(staging_path)) then
            call publish_receipt(unit, staging_path, cache_path)
            call open_required_file(unit, cache_path, action="read", status="old", form="unformatted")
            deallocate(staging_path,cache_path)
        end if
    end subroutine finish_cache_file
end module biorthogonal_angular_cache
