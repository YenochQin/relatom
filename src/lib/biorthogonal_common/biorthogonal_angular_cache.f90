! Validate completed biorthogonal angular caches. MPI callers use a private file per rank.
module biorthogonal_angular_cache
    use input_error_handling, only: fail_file_io
    use terminal_output, only: write_line, rank_prefix
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use biorthogonal_subshell_layout, only: kappa_by_group, kappa_group_count, max_biorthogonal_kappa_groups
    use biorthogonal_transition_selection, only: restrict_j_symmetries_flag, selected_initial_two_j_plus_one, &
        selected_final_two_j_plus_one, selected_initial_j_count, selected_final_j_count
    use orbital_csf_basis, only: csf_count, orbital_count
    implicit none (type, external)
    private
    public :: angular_cache_key, current_cache_key, open_cache_file, finish_cache_file

    ! The trailing record identifies the basis, process layout, kappa groups and selected symmetries.
    type :: angular_cache_key
        character(8) :: signature = "BIOTB001"
        character(64) :: basis
        integer :: dimensions(4), groups(max_biorthogonal_kappa_groups), selection(size(selected_initial_two_j_plus_one)), &
            selection_count
    end type

contains
    function current_cache_key(side, ranks, rank) result(key)
        integer, intent(in) :: side, ranks, rank
        type(angular_cache_key) :: key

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

    subroutine open_cache_file(path, key, save_cache, unit, available)
        use input_error_handling, only: open_required_file
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        character(*), intent(in) :: path
        type(angular_cache_key), intent(in) :: key
        logical, intent(in) :: save_cache
        integer, intent(out) :: unit
        logical, intent(out) :: available
        type(angular_cache_key) :: stored
        logical :: exists
        integer :: status, header(3)

        available = .false.
        inquire(file=path, exist=exists)
        if (exists) then
            ! A cache that cannot be opened or rewound is not a reusable input.
            unit = -1
            open(newunit=unit, file=path, status="old", action="read", form="unformatted", position="append", &
                iostat=status)
            if (status == 0) backspace(unit, iostat=status)
            if (status == 0) read(unit, iostat=status) stored
            if (status == 0) then
                available = stored%signature == key%signature .and. stored%basis == key%basis .and. &
                    all(stored%dimensions == key%dimensions) .and. all(stored%groups == key%groups) .and. &
                    stored%selection_count == key%selection_count .and. all(stored%selection == key%selection)
            end if
            if (available) then
                rewind(unit, iostat=status)
                if (status == 0) read(unit, iostat=status) header
                available = status == 0
                if (available) available = all(header == [key%dimensions(:2), kappa_group_count])
            end if
            if (available) then
                rewind(unit, iostat=status)
                available = status == 0
            end if
            if (available) then
                call write_line(output_unit, rank_prefix(key%dimensions(4), key%dimensions(3))// &
                    "Angular data read from file: "//path)
                return
            end if
            if (unit /= -1) close(unit)
            write(error_unit,*) rank_prefix(key%dimensions(4), key%dimensions(3))// &
                "Rebuilding incompatible or incomplete angular cache: ", path
        end if
        ! The caller writes the same angular records to a persistent or scratch file.
        if (save_cache) then
            call open_required_file(unit, path, &
                action="readwrite", status="replace", form="unformatted")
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
        integer, intent(in) :: unit
        integer :: record_status
        character(512) :: record_message
        type(angular_cache_key), intent(in) :: key
        ! Append the key after all coefficient blocks have been written.
        write(unit, iostat=record_status, iomsg=record_message) key
        if (record_status /= 0) &
            call fail_file_io("Writing angular cache completion record", record_status, record_message)
    end subroutine finish_cache_file
end module biorthogonal_angular_cache
