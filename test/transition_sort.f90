! Decode the actual block stream against an independent ascending-key scan.
program transition_sort
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
    use iso_fortran_env, only: int64, real64
    use binary_stream_writer, only: stream_writer, require_stream
    use grasp_parameters, only: radix => orbital_index_radix
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa
    use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count, initial_orbital_principal_n, &
        final_orbital_principal_n, initial_orbital_kappa, final_orbital_kappa
    use radial_grid_state, only: radial_point_count
    use radial_wavefunctions, only: allocate_radial_orbital_set, initial_radial_orbitals, final_radial_orbitals
    use map_merged_orbitals_interface, only: map_merged_orbitals
    use sort_transition_angular_coefficients_interface, only: transition_block_counts, begin_transition_block, &
        emit_transition_pair, sort_transition_angular_coefficients
    use transition_angular_generation, only: emit_tensor_pair
    use transition_angular_cache, only: cutoff
    use application_config, only: load_config
    implicit none (type, external)

    integer :: i, j, status, keys(81)
    character(16) :: mode

    ! Initial lacks merged orbital 1, final lacks orbital 10.
    orbital_count = 10
    orbital_principal_n(:10) = [(i,i=1,10)]
    orbital_kappa(:10) = -1
    initial_orbital_count = 9
    final_orbital_count = 9
    initial_orbital_principal_n(:9) = orbital_principal_n(2:10)
    final_orbital_principal_n(:9) = orbital_principal_n(:9)
    initial_orbital_kappa(:9) = -1
    final_orbital_kappa(:9) = -1
    call map_merged_orbitals
    radial_point_count = 8
    call allocate_radial_orbital_set(initial_radial_orbitals,9,status)
    if (status /= 0) error stop "initial orbital allocation"
    call allocate_radial_orbital_set(final_radial_orbitals,9,status)
    if (status /= 0) error stop "final orbital allocation"
    initial_radial_orbitals%last_grid_index = 8
    final_radial_orbitals%last_grid_index = 8
    keys = [((i*radix+j,j=1,9),i=2,10)]
    call get_command_argument(1,mode)
    select case (mode)
    case ("--check-config")
        call load_config("transition")
        error stop "Invalid batch size accepted"
    case ("nan_resident")
        call check([keys(1)],slots=1)
    case ("nan_disk")
        call check([keys(1)])
    case ("label")
        call check([2*radix])
    case ("initial")
        call check([radix+1])
    case ("final")
        call check([2*radix+10])
    case ("endpoint")
        final_radial_orbitals%last_grid_index(1) = 0
        call check([keys(1)])
    case ("length", "group", "zero", "partial")
        call check([keys(1),keys(2)])
    case ("")
        call check_emission()
        call check_denied_scatter()
        call check([integer ::])
        call check([0,0,0])
        call check([(keys(1),i=1,133)])
        call check(keys)
        call check([(keys(i),i=81,1,-1)])
        call check([0,keys(81),keys(2),keys(1),0,keys(2),keys(81),keys(1),keys(2)])
        call check([keys(1),0,keys(2),keys(3),keys(2),keys(1)],3)
        ! Exact fill, one record over, repeated flushes and an oversized pair.
        call check([integer ::],slots=1)
        call check([keys(1)],slots=1)
        call check([keys(1),keys(1)],slots=1,spilled=1)
        call check(keys,slots=7,spilled=77)
        call check([0,0,0],slots=2,spilled=2)
        call check([keys(1),0,keys(2),keys(3),keys(2),keys(1)],3,slots=1,spilled=2)
        call check([keys(1),0,keys(2),keys(3),keys(2),keys(1)],3,slots=2,spilled=1)
        call check([keys(1),0,keys(2),keys(3),keys(2),keys(1)],3,slots=4)
        call check([(keys(1),i=1,133)],slots=7,spilled=126)
        stop
    end select
    error stop "expected rejection"
contains
    subroutine check_emission()
        integer :: slots, right, k
        real(real64) :: above, below, invalid(3)

        above = nearest(cutoff,1.0_real64)
        below = nearest(cutoff,-1.0_real64)
        invalid = [ieee_value(cutoff,ieee_quiet_nan),ieee_value(cutoff,ieee_positive_inf), &
            ieee_value(cutoff,ieee_negative_inf)]
        do slots = 0,1
            do right = 1,2
                do k = 1,3
                    call check_term(slots,right,invalid(k),.true.,0)
                end do
                do k = -1,1,2
                    call check_term(slots,right,k*below,.false.,0)
                    call check_term(slots,right,k*cutoff,.false.,0)
                    call check_term(slots,right,k*above,.false.,1)
                end do
            end do
        end do
    end subroutine

    subroutine check_term(slots,right,value,invalid,expected)
        integer, intent(in) :: slots,right,expected
        real(real64), intent(in) :: value
        logical, intent(in) :: invalid
        type(transition_block_counts) :: counts
        type(stream_writer) :: output,scratch
        integer :: unit,groups,header(5),rows(2)
        integer(int64) :: total,bits
        real(real64) :: values(10)

        call output%open_scratch()
        call begin_transition_block(counts,output,slots)
        values = 0.0_real64
        if (invalid .and. right == 2) values(2) = 1.0_real64
        values(merge(3,1,right == 2)) = value
        call emit_tensor_pair(counts,scratch,4,5,6,7,2,right,values)
        if (invalid) then
            if (scratch%error%code == 0) error stop "Non-finite tensor accepted"
            if (index(scratch%error%message,"Blocks 4 -> 5, rows 6 -> 7") == 0) error stop "Missing tensor coordinates"
            if (scratch%handle() /= -1) error stop "Unexpected spill on rejection"
        else
            call require_stream(scratch)
        end if
        unit = -1
        if (scratch%handle() /= -1) call scratch%release_unit(unit)
        if ((unit /= -1) .neqv. (slots == 0 .and. expected == 1)) error stop "Unexpected tensor spill"
        call sort_transition_angular_coefficients(counts,unit,output,total,4,5,groups)
        if (unit /= -1) close(unit)
        if (total /= expected .or. groups /= expected) error stop "Wrong emission count"
        call output%release_unit(unit)
        call require_stream(output)
        if (expected == 1) then
            read(unit,pos=1) header,rows,bits
            if (header(4) /= merge(3*radix+3,2*radix+1,right == 2)) error stop "Tensor label"
            if (any(rows /= [6,7]) .or. bits /= transfer(value,0_int64)) error stop "Tensor payload"
        end if
        close(unit)
    end subroutine

    subroutine check_denied_scatter()
        type(transition_block_counts) :: counts
        type(stream_writer) :: output,scratch
        integer :: groups
        integer(int64) :: total

        call output%open_scratch()
        call begin_transition_block(counts,output,1)
        call emit_transition_pair(counts,scratch,1,1,[keys(1)],[1.0_real64])
        call require_stream(scratch)
        groups = -1
        call sort_transition_angular_coefficients(counts,-1,output,total,1,1,groups,scatter_limit=15_int64)
        if (output%error%code == 0 .or. groups /= 0 .or. total /= 1) error stop "Wrong denied scatter counts"
    end subroutine

    subroutine check(labels,terms_per_pair,slots,spilled)
        integer, contiguous, intent(in) :: labels(:)
        integer, optional, intent(in) :: terms_per_pair,slots,spilled
        integer :: capacity, disk_pairs
        type(stream_writer) :: output, scratch
        type(transition_block_counts) :: counts
        integer :: unit, sorted, j, k, stride, head(2), emitted_groups, groups, label, length, bra, ket
        integer :: pair_labels(size(labels))
        integer(int64) :: pair_bits(size(labels))
        integer :: rows(2,size(labels))
        integer(int64) :: skipped, bytes, pos, total
        real(real64), parameter :: pattern(5) = [1.e20_real64, -0.0_real64, 1.0_real64, -1.e20_real64, 0.0_real64]
        real(real64) :: values(size(labels)), value

        stride = 1
        if (present(terms_per_pair)) stride = terms_per_pair
        call output%open_scratch()
        call require_stream(output)
        capacity = 0
        disk_pairs = size(labels)/stride
        if (present(slots)) then
            capacity = slots
            disk_pairs = 0
        end if
        if (present(spilled)) disk_pairs = spilled
        call begin_transition_block(counts,output,capacity)
        do j=1,size(labels),stride
            k = j+stride-1
            rows(1,j:k) = 1+(j-1)/4
            rows(2,j:k) = 1+mod(j-1,4)
            values(j:k) = [(pattern(1+mod(label-1,5)),label=j,k)]
            if (mode == "nan_resident") values(j) = ieee_value(0.0_real64,ieee_quiet_nan)
            call emit_transition_pair(counts,scratch,rows(1,j),rows(2,j),labels(j:k),values(j:k))
            call require_stream(scratch)
        end do
        unit = -1
        if ((scratch%handle() /= -1) .neqv. (disk_pairs > 0)) error stop "unexpected scratch creation"
        if (disk_pairs > 0) then
            call scratch%release_unit(unit)
            call require_stream(scratch)
            ! Independently decode the exact C1 prefix. No batch framing is allowed.
            rewind(unit)
            do j=1,disk_pairs*stride,stride
                k = j+stride-1
                read(unit) bra,ket,length
                if (any([bra,ket] /= rows(:,j)) .or. length /= stride) error stop "scratch pair header"
                read(unit) pair_labels(j:k),pair_bits(j:k)
                if (any(pair_labels(j:k) /= labels(j:k))) error stop "scratch label order"
                if (any(pair_bits(j:k) /= transfer(values(j:k),[0_int64]))) error stop "scratch weight bits"
            end do
            inquire(unit=unit,pos=pos,size=bytes)
            if (pos /= bytes+1) error stop "trailing scratch data"
        end if
        ! Corrupt the sealed stream independently of the emission histogram.
        select case (mode)
        case ("length")
            write(unit) 1
        case ("group")
            write(unit,pos=13) keys(2)
        case ("zero")
            write(unit,pos=13) 0
        case ("partial")
            ! The second pair claims two terms, but only one follows.
            write(unit,pos=33) 2
        case ("nan_disk")
            ! Bypass the writer's finite-value check to test replay of damaged data.
            write(unit,pos=17) ieee_value(0.0_real64,ieee_quiet_nan)
        end select
        call sort_transition_angular_coefficients(counts,unit,output,total,2,3,emitted_groups,zero_labels=skipped)
        if (unit /= -1) close(unit)
        if (total /= count(labels/=0,kind=int64)) error stop "contribution count"
        if (skipped /= count(labels==0,kind=int64)) error stop "zero label count"
        call output%release_unit(sorted)
        call require_stream(output)
        read(sorted,pos=1) head,groups
        if (any(head /= [2,3]) .or. groups /= emitted_groups) error stop "block header"
        do k=1,size(keys)
            if (.not.any(labels==keys(k))) cycle
            read(sorted) label,length
            if (label /= keys(k) .or. length /= count(labels==label)) error stop "group header"
            groups = groups-1
            do j=1,size(labels)
                if (labels(j) /= label) cycle
                read(sorted) bra,ket,value
                if (any([bra,ket] /= rows(:,j))) error stop "row order"
                if (transfer(value,0_int64) /= transfer(values(j),0_int64)) error stop "weight bits"
            end do
        end do
        inquire(unit=sorted,pos=pos,size=bytes)
        if (groups /= 0 .or. pos /= bytes+1) error stop "group count or trailing data"
        close(sorted)
    end subroutine check
end program transition_sort
