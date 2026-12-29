module sort_transition_angular_coefficients_interface
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use grasp_parameters, only: orbital_index_radix, max_orbitals
    use orbital_csf_basis, only: orbital_count
    use binary_stream_writer, only: stream_writer, require_stream
    use transition_angular_cache, only: check_transition_allocation
    implicit none (type, external)
    private
    public :: transition_block_counts, begin_transition_block, emit_transition_pair, sort_transition_angular_coefficients

    type :: integral_group
        integer(int64) :: cursor = 0, limit = 0
    end type

    ! One instance per generated block pair. Zero labels are holes in the
    ! scratch stream and never contribute to the sorted group lengths.
    type :: transition_block_counts
        private
        type(integral_group), allocatable :: groups(:,:)
        integer(int64) :: pairs = 0, total = 0, skipped = 0
    end type
contains
    subroutine begin_transition_block(counts, output)
        type(transition_block_counts), intent(out) :: counts
        type(stream_writer), intent(inout) :: output
        integer :: status

        if (orbital_count < 1 .or. orbital_count > max_orbitals .or. orbital_count >= orbital_index_radix) &
            call output%fail("Begin transition block","Invalid merged orbital count")
        if (int(orbital_count,int64)*(orbital_index_radix+1_int64) > huge(0)) &
            call output%fail("Begin transition block","Orbital label overflow")
        call require_stream(output)
        ! Fortran's first index varies fastest, so (ket,bra) preserves packed order.
        allocate(counts%groups(orbital_count,orbital_count),stat=status)
        call check_transition_allocation(status,output)
    end subroutine begin_transition_block

    subroutine emit_transition_pair(counts, scratch, bra, ket, labels, coefficients)
        type(transition_block_counts), intent(inout) :: counts
        type(stream_writer), intent(inout) :: scratch
        integer, intent(in) :: bra, ket
        integer, contiguous, intent(in) :: labels(:)
        real(real64), contiguous, intent(in) :: coefficients(:)
        integer :: n, j, a, b

        n = size(labels)
        if (n < 1 .or. n > orbital_count .or. size(coefficients) /= n .or. min(bra,ket) < 1) then
            call scratch%fail("Emit transition pair","Invalid pair identity or length")
            return
        end if
        ! Count exactly the slice emitted after angular screening. Keep the
        ! existing three writes, including any zero labels and signed zeros.
        do j = 1,n
            if (labels(j) == 0) then
                counts%skipped = counts%skipped + 1
                cycle
            end if
            if (.not.decode_label(labels(j),a,b)) then
                call scratch%fail("Emit transition pair","Invalid scratch orbital label")
                return
            end if
            counts%groups(b,a)%limit = counts%groups(b,a)%limit + 1
            counts%total = counts%total + 1
        end do
        counts%pairs = counts%pairs + 1
        call scratch%append([bra,ket,n])
        call scratch%append(labels)
        call scratch%append(coefficients)
    end subroutine emit_transition_pair

    subroutine sort_transition_angular_coefficients(counts, coefficient_scratch_unit, output, total, print_details, &
        initial_block_index, final_block_index, process_layout, zero_labels)
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        use map_merged_orbitals_interface, only: valid_transition_orbitals
        use transition_matrix_workspace, only: requested_multipole_count
        type(transition_block_counts), intent(inout) :: counts
        integer(int64), intent(out) :: total
        integer, intent(in) :: coefficient_scratch_unit, initial_block_index, final_block_index
        type(stream_writer), intent(inout) :: output
        logical, intent(in) :: print_details
        integer, optional, intent(in) :: process_layout(2)
        integer(int64), optional, intent(out) :: zero_labels

        type(integral_group), allocatable :: groups(:,:)
        integer, allocatable :: bra_rows(:), ket_rows(:)
        real(real64), allocatable :: weights(:)
        integer :: labels(max_orbitals), bra, ket, n, j, a, b, status, group_count
        real(real64) :: coefficients(max_orbitals)
        integer(int64) :: first, last, position, pair, prefix, size_bytes, replayed, skipped
        character(160) :: message

        ! Consume this block's histogram without copying it or scanning the file.
        call move_alloc(counts%groups,groups)
        total = counts%total
        if (present(zero_labels)) zero_labels = counts%skipped
        if (total > huge(0)) call reject("Block exceeds transition offset capacity")
        inquire(unit=coefficient_scratch_unit,size=size_bytes,iostat=status)
        if (status /= 0) call reject("Cannot measure scratch stream")
        if (size_bytes /= 12_int64*(counts%pairs+total+counts%skipped)) call reject("Inconsistent scratch length")

        ! Turn counts into disjoint, zero-based half-open ranges.
        prefix = 0
        group_count = 0
        do a = 1, orbital_count
            do b = 1, orbital_count
                associate (g => groups(b,a))
                    if (g%limit == 0) cycle
                    if (.not.valid_transition_orbitals(a,b)) call reject("Invalid orbital mapping or radial endpoint")
                    group_count = group_count + 1
                    g%cursor = prefix
                    prefix = prefix + g%limit
                    g%limit = prefix
                end associate
            end do
        end do
        if (prefix /= total) call reject("Inconsistent group lengths")

        ! Replay each pair once, including zero-only pairs. Keep weights in
        ! emission order within each group without arithmetic on them.
        allocate(bra_rows(total),ket_rows(total),weights(total),stat=status)
        call check_transition_allocation(status,output)
        replayed = 0
        skipped = 0
        if (counts%pairs > 0) call rewind_input(coefficient_scratch_unit,output)
        do pair = 1,counts%pairs
            call read_pair(coefficient_scratch_unit,output,bra,ket,n,labels(:orbital_count),coefficients(:orbital_count))
            do j = 1,n
                if (labels(j) == 0) then
                    skipped = skipped + 1
                    cycle
                end if
                if (.not.decode_label(labels(j),a,b)) call reject("Invalid scratch orbital label")
                associate (g => groups(b,a))
                    if (g%cursor >= g%limit) call reject("Group overrun on scratch replay")
                    g%cursor = g%cursor + 1
                    position = g%cursor
                end associate
                bra_rows(position) = bra
                ket_rows(position) = ket
                weights(position) = coefficients(j)
                replayed = replayed + 1
            end do
        end do
        if (replayed /= total .or. skipped /= counts%skipped) call reject("Inconsistent scratch counts")

        call output%append([initial_block_index,final_block_index,orbital_count,requested_multipole_count])
        if (present(process_layout)) call output%append(process_layout)
        call output%append(group_count)
        call require_stream(output)
        if (total == 0) return
        if (print_details) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/,"  k"/," d  (rs)  Coefficients:"/,"  ab"/,/,/,&
                &"    a     b          r         s  Coefficient"/)')
        end if
        first = 1
        do a = 1, orbital_count
            do b = 1, orbital_count
                last = groups(b,a)%limit
                if (last == 0) cycle
                if (groups(b,a)%cursor /= last) call reject("Incomplete group on scratch replay")
                call output%append([a*orbital_index_radix+b,int(last-first+1)])
                do position = first,last
                    call output%append(bra_rows(position))
                    call output%append(ket_rows(position))
                    call output%append(weights(position))
                end do
                call require_stream(output)
                if (print_details) then
                    write (angular_debug_unit, '(2(2x,i2,a2))') orbital_principal_n(a),orbital_symmetry_labels(a), &
                        orbital_principal_n(b),orbital_symmetry_labels(b)
                    do position = first,last
                        write (angular_debug_unit, '(14x,1i6,2x,1i6,2x,1es23.15e3)') &
                            bra_rows(position),ket_rows(position),weights(position)
                    end do
                end if
                first = last + 1
            end do
        end do
        if (first-1 /= total) call reject("Inconsistent output count")
    contains
        subroutine reject(reason)
            character(*), intent(in) :: reason
            write(message,'(a,i0,a,i0,2a)') "Blocks ",initial_block_index," -> ",final_block_index,": ",reason
            call output%fail("Sort transition angular coefficients",trim(message))
            call require_stream(output)
        end subroutine reject
    end subroutine sort_transition_angular_coefficients

    logical function decode_label(label,left,right) result(valid)
        integer, intent(in) :: label
        integer, intent(out) :: left,right

        left = label/orbital_index_radix
        right = mod(label,orbital_index_radix)
        valid = min(left,right) >= 1 .and. max(left,right) <= orbital_count
    end function decode_label

    subroutine rewind_input(unit,output)
        integer, intent(in) :: unit
        type(stream_writer), intent(inout) :: output
        integer :: status
        character(256) :: message
        rewind(unit,iostat=status,iomsg=message)
        if (status /= 0) call output%fail("Rewind transition scratch",message,status)
        call require_stream(output)
    end subroutine

    ! The emitted pair count is known. Any premature EOF is an error.
    subroutine read_pair(unit,output,bra,ket,n,labels,coefficients)
        use ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: unit
        type(stream_writer), intent(inout) :: output
        integer, intent(out) :: bra,ket,n,labels(:)
        real(real64), intent(out) :: coefficients(:)
        integer :: status
        character(256) :: message

        read(unit,iostat=status,iomsg=message) bra,ket,n
        if (status /= 0) call output%fail("Read transition pair",message,status)
        call require_stream(output)
        if (min(bra,ket,n) < 1 .or. n > min(size(labels),size(coefficients))) &
            call output%fail("Read transition pair","Invalid pair identity or length")
        call require_stream(output)
        read(unit,iostat=status,iomsg=message) labels(:n),coefficients(:n)
        if (status /= 0) call output%fail("Read transition coefficients",message,status)
        call require_stream(output)
        if (.not.all(ieee_is_finite(coefficients(:n)))) call output%fail("Read transition coefficients","Non-finite value")
        call require_stream(output)
    end subroutine read_pair
end module sort_transition_angular_coefficients_interface
