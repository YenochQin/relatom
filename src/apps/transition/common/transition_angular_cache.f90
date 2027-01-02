! One ordered pair of CSF bases, one multipole and one rank per angular stream.
module transition_angular_cache
    use iso_fortran_env, only: int32, int64, real64, error_unit
    use binary_stream_writer, only: stream_writer
    use binary_stream_codec, only: put_i32, put_f64, check_native_input, stream_error
    use input_error_handling, only: fail_file_io
    use angular_screening, only: angular_convention, intermediate_cutoff
    use angular_cache_encoding, only: require_angular_cache_encoding
    use orbital_csf_basis, only: orbital_count
    use grasp_parameters, only: orbital_index_radix
    use transition_basis_blocks, only: transition_csf_basis_ids, block_directory, transition_block, &
        multipole_run, angular_block_index
    use transition_matrix_workspace, only: check_transition_allocation
    use transition_multipoles, only: multipole
    implicit none (type, external)
    private
    public :: open_cache, begin_cache, seal_cache, read_angular_block, cutoff

    ! Increment tensor_version if the angular conventions or selection rules change.
    integer, parameter :: format_version = 2, tensor_version = angular_convention
    real(real64), parameter :: cutoff = 1.0e-10_real64
    character(8), parameter :: completion = "TRN-DONE"
    integer(int64), parameter :: trailer_bytes = 16
contains
    ! Build only from validated live metadata. Compare the complete encoding,
    ! including threshold bits, without trusting any on-disk dimension.
    function cache_identity(op, blocks, ranks, rank) result(header)
        use orbital_csf_basis, only: orbital_principal_n, orbital_kappa
        use map_merged_orbitals_interface, only: merged_to_initial_orbital_index, merged_to_final_orbital_index
        type(multipole), intent(in) :: op
        type(block_directory), intent(in) :: blocks
        integer, intent(in) :: ranks, rank
        character(:), allocatable :: header
        integer :: i, next, status

        allocate(character(192+16*orbital_count+12*(size(blocks%initial)+size(blocks%final))) :: header,stat=status)
        call check_transition_allocation(status)
        header(:8) = "TRN--ANG"
        next = 9
        call pack([format_version,tensor_version,orbital_index_radix,orbital_count,size(blocks%initial), &
            size(blocks%final),op%code,merge(1,0,op%different_j),ranks,rank])
        header(49:64) = put_f64(cutoff)//put_f64(intermediate_cutoff)
        header(65:192) = transition_csf_basis_ids(1)//transition_csf_basis_ids(2)
        next = 193
        do i = 1,orbital_count
            call pack([orbital_principal_n(i),orbital_kappa(i),merged_to_initial_orbital_index(i), &
                merged_to_final_orbital_index(i)])
        end do
        call pack_side(blocks%initial)
        call pack_side(blocks%final)
    contains
        subroutine pack(values)
            integer, intent(in) :: values(:)
            integer :: j
            do j = 1,size(values)
                header(next:next+3) = put_i32(values(j))
                next = next+4
            end do
        end subroutine pack

        subroutine pack_side(side)
            type(transition_block), intent(in) :: side(:)
            integer :: j
            do j = 1,size(side)
                call pack([side(j)%j_code,side(j)%parity,side(j)%csfs])
            end do
        end subroutine pack_side
    end function cache_identity

    subroutine open_cache(names, op, blocks, ranks, rank, run, header, output)
        use iso_c_binding, only: c_null_char
        use posix_services, only: check_target, stream_stored_size
        use terminal_output, only: rank_prefix
        use calculation_state_files, only: state_pair_output_path
        use calculation_input_defaults, only: angular_output_dump_flag
        character(*), intent(in) :: names(2)
        type(multipole), intent(in) :: op
        type(block_directory), intent(in) :: blocks
        integer, intent(in) :: ranks, rank
        type(multipole_run), intent(inout) :: run
        type(stream_writer), intent(inout) :: output
        character(:), allocatable, intent(out) :: header
        character(16) :: initial_name_length
        character(2) :: label
        integer(int64) :: bytes
        integer :: status
        logical :: exists

        call require_angular_cache_encoding()
        header = cache_identity(op,blocks,ranks,rank)
        allocate(run%angular(size(blocks%initial),size(blocks%final)),stat=status)
        call check_transition_allocation(status)
        write(initial_name_length,"(i0)") len_trim(names(1))
        label = merge("e","m",op%electric)//op%name(2:2)
        run%path = state_pair_output_path(names(1),names(2),".rtransition."//label//".angular.cache", &
            prefix=trim(initial_name_length)//".",create_directory=angular_output_dump_flag == 1)
        inquire(file=run%path,exist=exists,iostat=status)
        if (status /= 0) then
            run%unit = -1
            call output%fail("Locate transition cache",run%path,status)
            return
        end if
        run%local_hit = .false.
        if (exists) then
            ! Reject devices and directories before a stream read can block or mimic EOF.
            status = stream_stored_size(run%path//c_null_char,bytes)
            if (status /= 0) then
                run%unit = -1
                call output%fail("Inspect transition cache",run%path,status)
                return
            end if
            open(newunit=run%unit,file=run%path,status="old",action="read",form="unformatted",access="stream",iostat=status)
            if (status /= 0) then
                run%unit = -1
                call output%fail("Open transition cache",run%path,status)
                return
            end if
            call probe_cache(run,blocks,header,ranks,rank)
            if (run%local_hit) return
            close(run%unit,iostat=status)
            if (status /= 0) then
                run%unit = -1
                call output%fail("Close transition cache",run%path,status)
                return
            end if
            run%unit = -1
            write(error_unit,*) rank_prefix(rank,ranks)// &
                "Rebuilding incompatible or incomplete transition cache: ",run%path
        else
            ! INQUIRE can also report a missing path for an inaccessible parent.
            status = check_target(run%path//c_null_char)
            if (status /= 0) then
                run%unit = -1
                call output%fail("Locate transition cache",run%path,status)
                return
            end if
        end if
    end subroutine open_cache

    subroutine begin_cache(output,path,header)
        use calculation_input_defaults, only: angular_output_dump_flag
        type(stream_writer), intent(inout) :: output
        character(*), intent(in) :: path, header
        type(stream_error) :: error
        if (angular_output_dump_flag == 1) then
            call output%open_staged(path)
        else
            call output%open_scratch()
        end if
        call output%append(header)
        call output%check_size(len(header,kind=int64))
        if (output%error%code /= 0) return
        call check_native_input(output%handle(),error)
        if (error%code /= 0) call output%fail(error%operation,error%message)
    end subroutine begin_cache

    ! EOF or an invalid field means a miss. Other I/O failures are fatal.
    logical function readable(status) result(ok)
        integer, intent(in) :: status
        ok = status == 0
        if (.not.ok .and. .not.is_iostat_end(status)) &
            call fail_file_io("Read transition cache",status,"TRN--ANG stream read failed")
    end function readable

    subroutine check_envelope(unit, header, limit, ok)
        integer, intent(in) :: unit
        character(*), intent(in) :: header
        integer(int64), intent(out) :: limit
        logical, intent(out) :: ok
        character(len(header)) :: stored
        character(8) :: marker
        integer(int64) :: bytes, preceding
        integer :: status

        ok = .false.
        inquire(unit=unit,size=bytes,iostat=status)
        if (status /= 0) call fail_file_io("Measure transition cache",status,"Cannot determine stream size")
        limit = bytes-trailer_bytes
        if (limit < len(header)) return
        call require_angular_cache_encoding(unit)
        read(unit,pos=1,iostat=status) stored
        if (.not.readable(status)) return
        if (stored /= header) return
        read(unit,pos=limit+1,iostat=status) preceding,marker
        if (.not.readable(status)) return
        ok = preceding == limit .and. marker == completion
    end subroutine check_envelope

    subroutine probe_cache(run, blocks, header, ranks, rank)
        type(multipole_run), intent(inout) :: run
        type(block_directory), intent(in) :: blocks
        character(*), intent(in) :: header
        integer, intent(in) :: ranks, rank
        integer(int64) :: pos, limit
        integer :: i, f
        logical :: ok

        call check_envelope(run%unit,header,limit,ok)
        if (.not.ok) return
        pos = len(header,kind=int64)
        do i = 1,size(blocks%initial)
            do f = 1,size(blocks%final)
                call parse_block(run%unit,blocks%initial(i),blocks%final(f),run%allowed(i,f),ranks,rank, &
                    pos,limit,.false.,run%angular(i,f),ok)
                if (.not.ok) return
                pos = run%angular(i,f)%after
            end do
        end do
        run%local_hit = pos == limit
    end subroutine probe_cache

    subroutine seal_cache(output, unit, header)
        use input_error_handling, only: track_staging
        use transition_coordination, only: close_transition_reader
        type(stream_writer), intent(inout) :: output
        integer, intent(out) :: unit
        character(*), intent(in) :: header
        integer(int64) :: bytes, limit
        integer :: status
        logical :: ok
        character(:), allocatable :: staging

        bytes = output%tell()
        call output%append(bytes)
        call output%append(completion)
        call output%seal_for_read(unit)
        if (output%error%code /= 0) return
        staging = output%staging_path()
        if (len(staging) > 0) then
            call track_staging(unit,staging,status)
            if (status /= 0) then
                call close_transition_reader(unit)
                call output%fail("Track sealed cache",staging,status)
                return
            end if
        end if
        call check_envelope(unit,header,limit,ok)
        if (.not.ok .or. bytes /= limit) then
            call close_transition_reader(unit)
            call output%fail("Reopen transition cache","Invalid TRN--ANG header or trailer")
        end if
    end subroutine seal_cache

    subroutine read_angular_block(run, bra, ket, process_layout)
        type(multipole_run), intent(in) :: run
        type(transition_block), intent(in) :: bra, ket
        integer, optional, intent(in) :: process_layout(2)
        type(angular_block_index) :: actual
        integer :: ranks, rank
        logical :: ok

        ranks = 1
        rank = -1
        if (present(process_layout)) then
            ranks = process_layout(1)
            rank = process_layout(2)
        end if
        associate (entry => run%angular(bra%index,ket%index))
            call parse_block(run%unit,bra,ket,run%allowed(bra%index,ket%index),ranks,rank, &
                entry%first,entry%after,.true.,actual,ok)
            if (.not.ok) call fail_file_io("Read transition block",1,run%path)
            if (actual%after /= entry%after .or. actual%groups /= entry%groups .or. actual%terms /= entry%terms) &
                call fail_file_io("Changed transition block",1,run%path)
        end associate
    end subroutine read_angular_block

    ! Walk the same records for probing and consumption. Only consumption can
    ! grow the contraction workspace. Positions are zero-based byte offsets.
    subroutine parse_block(unit, bra, ket, allowed, ranks, rank, first, limit, load, entry, ok)
        use ieee_arithmetic, only: ieee_is_finite
        use map_merged_orbitals_interface, only: valid_transition_orbitals
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        use transition_matrix_workspace, only: reserve_transition_groups, transition_coefficient_capacity, &
            transition_angular_coefficients, transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_integral_count, transition_integral_coefficient_offsets, packed_transition_integral_labels
        integer, intent(in) :: unit, ranks, rank
        type(transition_block), intent(in) :: bra, ket
        logical, intent(in) :: allowed, load
        integer(int64), intent(in) :: first, limit
        type(angular_block_index), intent(out) :: entry
        logical, intent(out) :: ok
        integer, parameter :: page_size = 1024
        integer(int32) :: words(4,page_size)
        integer :: status, header(3), label, previous, n, k, left, take, j, row, col, last_row, last_col, used
        integer(int64) :: pos, max_pairs, owned
        real(real64) :: weight

        ok = .false.
        if (limit-first < 12) return
        read(unit,pos=first+1,iostat=status) header
        if (.not.readable(status)) return
        if (any(header(:2) /= [bra%index,ket%index])) return
        if (header(3) < 0 .or. header(3) > orbital_count**2) return
        if (.not.allowed .and. header(3) /= 0) return
        owned = (int(bra%csfs,int64)+ranks-1-max(0,rank))/ranks
        max_pairs = owned*ket%csfs
        entry%first = first
        entry%groups = header(3)
        if (load) then
            call reserve_transition_groups(entry%groups,status)
            call check_transition_allocation(status)
        end if
        pos = first+12
        previous = 0
        used = 0
        do k = 1,entry%groups
            if (limit-pos < 8) return
            read(unit,iostat=status) label,n
            if (.not.readable(status)) return
            pos = pos+8
            if (label <= previous) return
            if (.not.valid_transition_orbitals(label/orbital_index_radix,mod(label,orbital_index_radix))) return
            if (n < 1 .or. n > max_pairs .or. n > huge(0)-used .or. n > (limit-pos)/16) return
            previous = label
            if (load) then
                packed_transition_integral_labels(k) = label
                transition_integral_coefficient_offsets(k) = used
                do while (used+n > transition_coefficient_capacity)
                    call resize_transition_integral_arrays(transition_bra_csf_indices,transition_ket_csf_indices, &
                        transition_angular_coefficients,transition_coefficient_capacity,2,populated=used)
                end do
            end if
            last_row = 0
            last_col = 0
            left = n
            do while (left > 0)
                take = min(left,page_size)
                read(unit,iostat=status) words(:,:take)
                if (.not.readable(status)) return
                do j = 1,take
                    row = words(1,j)
                    col = words(2,j)
                    if (row < 1 .or. row > bra%csfs .or. col < 1 .or. col > ket%csfs) return
                    if (rank >= 0) then
                        if (mod(row-1,ranks) /= rank) return
                    end if
                    if (row < last_row .or. (row == last_row .and. col <= last_col)) return
                    last_row = row
                    last_col = col
                    weight = transfer(words(3:4,j),0.0_real64)
                    if (.not.ieee_is_finite(weight)) return
                    if (load) then
                        transition_bra_csf_indices(used+j) = row
                        transition_ket_csf_indices(used+j) = col
                        transition_angular_coefficients(used+j) = weight
                    end if
                end do
                used = used+take
                pos = pos+16_int64*take
                left = left-take
            end do
        end do
        if (load) then
            transition_integral_coefficient_offsets(entry%groups+1) = used
            transition_integral_count = entry%groups
        end if
        entry%after = pos
        entry%terms = used
        ok = .true.
    end subroutine parse_block
end module transition_angular_cache
