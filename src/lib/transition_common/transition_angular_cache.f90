! Cache one radiative multipole for an ordered pair of CSF bases.
module transition_angular_cache
    use, intrinsic :: iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer, stream_error, require_stream
    use binary_stream_codec, only: check_native_input
    use input_error_handling, only: fail_file_io
    use angular_cache_encoding, only: require_angular_cache_encoding
    use terminal_output, only: write_line, rank_prefix
    use calculation_state_files, only: state_pair_output_path
    use calculation_input_defaults, only: angular_output_dump_flag
    use orbital_csf_basis, only: orbital_count
    use transition_basis_blocks, only: transition_csf_basis_ids
    use transition_matrix_workspace, only: requested_multipole_count
    use transition_off_diagonal_flags, only: different_j_only
    implicit none (type, external)
    private
    public :: open_cache, finish_cache, check_transition_allocation

    ! 152-byte identity followed by block pairs, then the preceding byte count and completion tag.
    character(8), parameter :: completion = "TRN-DONE"
    integer(int64), parameter :: trailer_bytes = 16
    type :: transition_cache_key
        character(8) :: signature = "TRN--ANG"
        character(64) :: bases(2)
        integer :: multipole, different_j, ranks, rank
    end type

contains
    ! Allocation failures must abort the communicator before the next reduction.
    subroutine check_transition_allocation(status,output)
        integer, intent(in) :: status
        type(stream_writer), optional, intent(inout) :: output
        if (status == 0) return
        if (present(output)) call output%abort()
        call fail_file_io("Transition angular workspace",status,"Cannot allocate array")
    end subroutine

    subroutine open_cache(names, multipole, ranks, rank, unit, available, output)
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        character(*), intent(in) :: names(2)
        integer, intent(in) :: multipole, ranks, rank
        integer, intent(out) :: unit
        logical, intent(out) :: available
        type(stream_writer), intent(inout) :: output
        type(stream_error) :: error
        type(transition_cache_key) :: key, stored
        character(8) :: marker
        integer(int64) :: bytes, preceding_bytes
        character(16) :: initial_name_length, multipole_rank
        character :: multipole_kind
        character(:), allocatable :: path
        integer :: status, header(6), fields
        logical :: exists

        call require_angular_cache_encoding()
        key%bases = transition_csf_basis_ids
        key%multipole = multipole
        key%different_j = merge(1, 0, different_j_only(multipole))
        key%ranks = ranks
        key%rank = rank
        ! Keep the length-prefixed cache path for existing caches.
        write(initial_name_length, "(I0)") len_trim(names(1))
        write(multipole_rank, "(I0)") abs(multipole)
        multipole_kind = merge("e", "m", sign(1, multipole) == (-1)**abs(multipole))
        path = state_pair_output_path(names(1), names(2), ".rtransition."//multipole_kind//trim(multipole_rank)// &
            ".angular.cache", prefix=trim(initial_name_length)//".", create_directory=angular_output_dump_flag == 1)
        inquire(file=path, exist=exists)
        available = .false.
        if (exists) then
            unit = -1
            open(newunit=unit, file=path, status="old", action="read", form="unformatted", access="stream", &
                iostat=status)
            if (status /= 0) call fail_file_io("Open transition cache",status,path)
            call require_angular_cache_encoding(unit)
            inquire(unit=unit, size=bytes, iostat=status)
            if (status == 0) then
                if (bytes < 152 + 20 + trailer_bytes) status = 1
            end if
            if (status == 0) read(unit, pos=bytes-trailer_bytes+1, iostat=status) preceding_bytes, marker
            if (status == 0) then
                if (marker /= completion .or. preceding_bytes /= bytes-trailer_bytes) status = 1
            end if
            if (status == 0) read(unit, pos=1, iostat=status) stored
            if (status == 0) then
                available = stored%signature == key%signature .and. all(stored%bases == key%bases) .and. &
                    stored%multipole == multipole .and. stored%different_j == key%different_j .and. &
                    stored%ranks == ranks .and. stored%rank == rank
            end if
            if (available) then
                ! MPI block headers contain two additional fields, including in single-rank runs.
                fields = merge(6, 4, rank >= 0)
                read(unit, iostat=status) header(:fields)
                available = status == 0
                if (available) available = all(header(:4) == [1, 1, orbital_count, requested_multipole_count])
                if (available .and. rank >= 0) available = all(header(5:6) == [ranks, rank])
            end if
            if (available) then
                read(unit, pos=1, iostat=status) stored
                available = status == 0
            end if
            if (available) then
                call write_line(output_unit, rank_prefix(rank, ranks)// &
                    "Angular data read from file: "//path)
                return
            end if
            close(unit,iostat=status)
            if (status /= 0) call fail_file_io("Close transition cache",status,path)
            write(error_unit,*) rank_prefix(rank, ranks)// &
                "Rebuilding incompatible or incomplete transition cache: ", path
        end if
        ! Scratch and persistent files use the same angular record layout.
        if (angular_output_dump_flag == 1) then
            call output%open_staged(path)
        else
            call output%open_scratch()
        end if
        call output%append(key%signature)
        call output%append(key%bases(1))
        call output%append(key%bases(2))
        call output%append([key%multipole,key%different_j,key%ranks,key%rank])
        call output%check_size(152_int64)
        call require_stream(output)
        call check_native_input(output%handle(),error)
        if (error%code /= 0) call output%fail(error%operation,error%message)
        call require_stream(output)
    end subroutine

    subroutine finish_cache(output,unit)
        type(stream_writer), intent(inout) :: output
        integer, intent(out) :: unit
        integer(int64) :: bytes
        integer :: status
        type(transition_cache_key) :: stored

        bytes = output%tell()
        call output%append(bytes)
        call output%append(completion)
        call output%finish_for_read(unit)
        call require_stream(output)
        call require_angular_cache_encoding(unit)
        read(unit,pos=1,iostat=status) stored
        if (status /= 0) call fail_file_io("Reopen transition cache",status,"Unreadable header")
    end subroutine
end module transition_angular_cache
