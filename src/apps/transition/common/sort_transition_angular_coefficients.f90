module sort_transition_angular_coefficients_interface
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use binary_stream_writer, only: stream_writer, require_stream
    use transition_angular_cache, only: check_transition_allocation
    implicit none (type, external)
    private
    public :: sort_transition_angular_coefficients

    type :: integral_group
        integer(int64) :: cursor = 0, limit = 0
    end type
contains
    subroutine sort_transition_angular_coefficients(coefficient_scratch_unit, output, print_details, &
        initial_block_index, final_block_index, process_layout, zero_labels)
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use grasp_parameters, only: orbital_index_radix, max_orbitals
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
        use map_merged_orbitals_interface, only: valid_transition_orbitals
        use transition_matrix_workspace, only: requested_multipole_count
        integer, intent(in) :: coefficient_scratch_unit, initial_block_index, final_block_index
        type(stream_writer), intent(inout) :: output
        logical, intent(in) :: print_details
        integer, optional, intent(in) :: process_layout(2)
        integer(int64), optional, intent(out) :: zero_labels

        ! Only physical orbital pairs need buckets. Fortran's first dimension
        ! varies fastest, so (ket,bra) visits packed labels in ascending order.
        type(integral_group), allocatable :: groups(:,:)
        integer, allocatable :: bra_rows(:), ket_rows(:)
        real(real64), allocatable :: weights(:)
        integer :: labels(max_orbitals), bra, ket, n, j, a, b, status, group_count
        real(real64) :: coefficients(max_orbitals)
        integer(int64) :: total, first, last, position, skipped, prefix, size_bytes, consumed
        character(160) :: message

        if (orbital_count < 1 .or. orbital_count > max_orbitals .or. orbital_count >= orbital_index_radix) &
            call reject("Invalid merged orbital count")
        if (int(orbital_count,int64)*(orbital_index_radix+1_int64) > huge(0)) call reject("Orbital label overflow")
        allocate(groups(orbital_count,orbital_count),stat=status)
        call check_transition_allocation(status,output)

        ! Count on the first scratch pass. A zero label is a legacy hole,
        ! whereas a zero weight still occupies its original position.
        call rewind_input(coefficient_scratch_unit,output)
        total = 0
        skipped = 0
        consumed = 0
        do while (read_pair(coefficient_scratch_unit,output,bra,ket,n,labels(:orbital_count),coefficients(:orbital_count)))
            consumed = consumed + 12_int64*int(1+n,int64)
            do j = 1,n
                if (labels(j) == 0) then
                    skipped = skipped + 1
                    cycle
                end if
                call decode(labels(j),a,b)
                groups(b,a)%limit = groups(b,a)%limit + 1
                total = total + 1
            end do
        end do
        inquire(unit=coefficient_scratch_unit,size=size_bytes,iostat=status)
        if (status /= 0) call reject("Cannot measure scratch stream")
        if (consumed /= size_bytes) call reject("Incomplete scratch pair header")
        if (present(zero_labels)) zero_labels = skipped
        if (total > huge(0)) call reject("Block exceeds transition offset capacity")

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

        ! The second pass advances only the cursor for this key. No reordering
        ! or arithmetic on equal-key weights occurs, including across pairs.
        if (total > 0) then
            allocate(bra_rows(total),ket_rows(total),weights(total),stat=status)
            call check_transition_allocation(status,output)
            call rewind_input(coefficient_scratch_unit,output)
            do while (read_pair(coefficient_scratch_unit,output,bra,ket,n,labels(:orbital_count),coefficients(:orbital_count)))
                do j = 1,n
                    if (labels(j) == 0) cycle
                    call decode(labels(j),a,b)
                    associate (g => groups(b,a))
                        if (g%cursor >= g%limit) call reject("Group overrun on scratch replay")
                        g%cursor = g%cursor + 1
                        position = g%cursor
                    end associate
                    bra_rows(position) = bra
                    ket_rows(position) = ket
                    weights(position) = coefficients(j)
                end do
            end do
        end if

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
        subroutine decode(label,left,right)
            integer, intent(in) :: label
            integer, intent(out) :: left,right

            left = label/orbital_index_radix
            right = mod(label,orbital_index_radix)
            if (min(left,right) < 1 .or. max(left,right) > orbital_count) call reject("Invalid scratch orbital label")
        end subroutine decode

        subroutine reject(reason)
            character(*), intent(in) :: reason
            write(message,'(a,i0,a,i0,2a)') "Blocks ",initial_block_index," -> ",final_block_index,": ",reason
            call output%fail("Sort transition angular coefficients",trim(message))
            call require_stream(output)
        end subroutine reject
    end subroutine sort_transition_angular_coefficients

    subroutine rewind_input(unit,output)
        integer, intent(in) :: unit
        type(stream_writer), intent(inout) :: output
        integer :: status
        character(256) :: message
        rewind(unit,iostat=status,iomsg=message)
        if (status /= 0) call output%fail("Rewind transition scratch",message,status)
        call require_stream(output)
    end subroutine

    ! Both passes consume the same bounded pair format. The writer emits only
    ! nonempty pairs and at most one label per orbital.
    logical function read_pair(unit,output,bra,ket,n,labels,coefficients) result(found)
        use iso_fortran_env, only: iostat_end
        use ieee_arithmetic, only: ieee_is_finite
        integer, intent(in) :: unit
        type(stream_writer), intent(inout) :: output
        integer, intent(out) :: bra,ket,n,labels(:)
        real(real64), intent(out) :: coefficients(:)
        integer :: status
        character(256) :: message

        read(unit,iostat=status,iomsg=message) bra,ket,n
        found = status /= iostat_end
        if (.not.found) return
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
    end function
end module sort_transition_angular_coefficients_interface
