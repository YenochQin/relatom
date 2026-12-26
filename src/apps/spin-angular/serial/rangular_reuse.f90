! Cache scalar and Coulomb contributions for matching CSF pairs within a block.
! Replay the kernel's coefficient order using the current pair's orbital indices.
module rangular_reuse
    ! Module dependencies
    use iso_fortran_env, only: int64
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: orbital_count, csf_subshell_occupations, orbital_kappa
    use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes, csf_total_j_slot, csf_parity_slot
    use angular_coefficient_buffer_state, only: &
        angular_coefficient_count, angular_buffer_capacity, angular_coefficient_labels, angular_coefficients
    use debug_output_settings, only: angular_coefficient_debug_flag, closed_shell_breit_debug_flag, ibug3, &
        angular_debug_flags, general_debug_flags
    use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
    use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
    use closed_shell_mcp, only: calculate_closed_shell_mcp
    use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_angular_reuse, begin_reuse_block, end_reuse_block, load_reused_pair, reuse_requested

    ! Derived types
    type :: pair_entry
        ! Components
        integer(int64) :: key_hash
        integer :: first_key_word_index, key_word_count, first_term_index, term_count, bra_orbital_slot, ket_orbital_slot
        real(real64) :: scalar_coefficient
    end type pair_entry

    ! Module state
    type(pair_entry), allocatable :: cache_entries(:)
    integer, allocatable :: bucket_entry_indices(:), cached_term_labels(:,:)
    integer(int64), allocatable :: cached_key_words(:)
    real(real64), allocatable :: cached_term_coefficients(:)
    integer :: entry_count, stored_key_word_count, stored_term_count, report_unit = 0
    integer(int64) :: byte_limit = 0, reserved_bytes, fixed_bytes, entry_bytes
    integer(int64) :: pair_count, cache_hit_count, cache_miss_count, cache_bypass_count, uncached_miss_count, &
        & occupied_bucket_probe_count
    logical :: reuse_cache_active = .false., report_open = .false.
    logical, protected :: reuse_requested = .false.
contains
    subroutine configure_angular_reuse(memory_mib, statistics_path)
        ! Arguments
        integer, intent(in) :: memory_mib
        character(len=*), intent(in) :: statistics_path

        ! Local declarations
        integer :: open_status
        logical :: exists
        byte_limit = int(memory_mib,int64)*1048576_int64
        reuse_requested = memory_mib > 0
        if (len_trim(statistics_path) == 0) return
        if (.not. reuse_requested) error stop "--reuse-stats requires --reuse-cache-mib > 0"
        ! Guard existing reports before STATUS="NEW"; a failed AOCC
        ! output connection can otherwise unlink the existing path.
        inquire(file=statistics_path,exist=exists,iostat=open_status)
        if (open_status /= 0) error stop "Cannot inspect report path"
        if (exists) error stop "Cannot create reuse statistics file (it must not already exist)"
        open(newunit=report_unit, file=statistics_path, status="new", action="write", iostat=open_status)
        if (open_status /= 0) error stop "Cannot create reuse statistics file (it must not already exist)"
        report_open = .true.
        write(report_unit,"(A)") "block,pairs,hits,misses,bypasses,not_stored,entries,probes," // &
            "cache_reserved_bytes,cache_used_bytes,cache_limit_bytes"
    end subroutine configure_angular_reuse

    ! All arithmetic stays below 2**48; no signed integer overflow is required.
    ! Hashes select buckets. Every hit compares the complete key.
    pure function mix_hash_word(running_hash, key_word) result(updated_hash)
        ! Arguments
        integer(int64), intent(in) :: running_hash, key_word
        integer(int64) :: updated_hash
        updated_hash = iand(running_hash*65599_int64 + ibits(key_word,0,32), 2147483647_int64)
        updated_hash = iand(updated_hash*65599_int64 + ibits(key_word,32,32), 2147483647_int64)
    end function mix_hash_word

    subroutine begin_reuse_block()
        ! Local declarations
        integer :: entry_capacity, bucket_count, key_word_capacity, cached_term_capacity, allocation_status
        integer(int64) :: remaining_cache_bytes
        type(pair_entry) :: entry_size_sample
        pair_count = 0; cache_hit_count = 0; cache_miss_count = 0; cache_bypass_count = 0; uncached_miss_count = &
            & 0; occupied_bucket_probe_count = 0
        entry_count = 0; stored_key_word_count = 0; stored_term_count = 0
        reserved_bytes = 0; fixed_bytes = 0
        entry_bytes = storage_size(entry_size_sample,kind=int64)/8
        reuse_cache_active = .false.
        if (.not. reuse_requested) return
        ! Debug printouts require execution of the original kernels for each pair.
        if (angular_coefficient_debug_flag /= 0 .or. closed_shell_breit_debug_flag /= 0 .or. ibug3 /= 0 .or. &
            any(angular_debug_flags) .or. any(general_debug_flags)) return
        entry_capacity = int(min(byte_limit/512, 1048576_int64))
        bucket_count = 2
        do while (bucket_count < 2*entry_capacity)
            bucket_count = 2*bucket_count
        end do
        fixed_bytes = 4_int64*bucket_count
        remaining_cache_bytes = byte_limit - fixed_bytes - entry_bytes*entry_capacity
        key_word_capacity = int(remaining_cache_bytes/2/8)
        cached_term_capacity = int((remaining_cache_bytes - 8_int64*key_word_capacity)/28)
        allocate(bucket_entry_indices(bucket_count), cache_entries(entry_capacity), &
            cached_key_words(key_word_capacity), cached_term_labels(5,cached_term_capacity), &
                & cached_term_coefficients(cached_term_capacity), stat=allocation_status)
        if (allocation_status /= 0) then
            call release_cache()
            fixed_bytes = 0
            return
        end if
        reserved_bytes = fixed_bytes + entry_bytes*entry_capacity + 8_int64*key_word_capacity + 28_int64*cached_term_capacity
        bucket_entry_indices = 0
        reuse_cache_active = .true.
    end subroutine begin_reuse_block

    pure function shell_word(orbital_index, csf_index) result(packed_shell_word)
        ! Arguments
        integer, intent(in) :: orbital_index, csf_index
        integer(int64) :: packed_shell_word

        ! Local declarations
        integer :: quantum_code_index
        packed_shell_word = iand(int(csf_subshell_occupations(orbital_index,csf_index),int64),255_int64)
        do quantum_code_index = 1, 3
            packed_shell_word = ior(packed_shell_word,shiftl(iand(int(csf_subshell_quantum_codes(orbital_index, &
                & quantum_code_index,csf_index),int64),255_int64),8*quantum_code_index))
        end do
        packed_shell_word = ior(packed_shell_word,shiftl(int(csf_angular_codes(orbital_index,csf_index),int64),32))
    end function shell_word

    subroutine pair_key(bra_csf_index, ket_csf_index, pair_key_words, key_word_count, orbital_indices_by_slot, &
        & orbital_slots_by_index, key_hash)
        ! Arguments
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer(int64), intent(out) :: pair_key_words(3+2*max_orbitals), key_hash
        integer, intent(out) :: key_word_count, orbital_indices_by_slot(0:max_orbitals), orbital_slots_by_index(max_orbitals)

        ! Local declarations
        integer :: orbital_index, occupied_orbital_slot, key_word_index
        pair_key_words(1:3) = [int(csf_angular_codes(csf_total_j_slot,bra_csf_index), &
            & int64)*csf_angular_codes(csf_parity_slot,bra_csf_index), &
            int(csf_angular_codes(csf_total_j_slot,ket_csf_index),int64)*csf_angular_codes(csf_parity_slot,ket_csf_index), &
            int(merge(1,0,bra_csf_index==ket_csf_index),int64)]
        occupied_orbital_slot = 0
        orbital_indices_by_slot = 0
        orbital_slots_by_index = 0
        key_word_count = 3
        do orbital_index = 1, orbital_count
            ! Removing only jointly empty shells preserves the union's ordering,
            ! bra/ket equality pattern, fermion phases and every coupling chain.
            if (csf_subshell_occupations(orbital_index,bra_csf_index) == 0 .and. csf_subshell_occupations(orbital_index, &
                & ket_csf_index) == 0) cycle
            occupied_orbital_slot = occupied_orbital_slot + 1
            orbital_indices_by_slot(occupied_orbital_slot) = orbital_index
            orbital_slots_by_index(orbital_index) = occupied_orbital_slot
            pair_key_words(key_word_count+1) = ior(shiftl(int(orbital_kappa(orbital_index),int64),40), &
                & shell_word(orbital_index,bra_csf_index))
            pair_key_words(key_word_count+2) = shell_word(orbital_index,ket_csf_index)
            key_word_count = key_word_count + 2
        end do
        key_hash = 1
        do key_word_index = 1, key_word_count
            key_hash = mix_hash_word(key_hash,pair_key_words(key_word_index))
        end do
        key_hash = ieor(key_hash,shiftr(key_hash,16))
    end subroutine pair_key

    subroutine original_pair(bra_csf_index, ket_csf_index, bra_orbital_index, ket_orbital_index, scalar_coefficient)
        ! Arguments
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer, intent(out) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(out) :: scalar_coefficient

        ! Local declarations
        real(real64) :: shell_coefficients(max_orbitals)
        bra_orbital_index = 0; ket_orbital_index = 0; shell_coefficients = 0
        if (bra_csf_index /= ket_csf_index) call calculate_one_electron_scalar_coefficients(bra_csf_index,ket_csf_index, &
            & bra_orbital_index,ket_orbital_index, &
            & shell_coefficients)
        ! The scalar kernel can return before assigning the other outputs when orbital_a is zero.
        scalar_coefficient = 0
        if (bra_orbital_index /= 0) then
            if (bra_orbital_index /= ket_orbital_index) scalar_coefficient = shell_coefficients(1)
        else
            ket_orbital_index = 0
        end if
        angular_coefficient_count = 0
        call calculate_two_electron_angular_coefficients(bra_csf_index,ket_csf_index,calculate_closed_shell_mcp,0,1)
    end subroutine original_pair

    subroutine load_reused_pair(bra_csf_index, ket_csf_index, bra_orbital_index, ket_orbital_index, scalar_coefficient)
        ! Arguments
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer, intent(out) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(out) :: scalar_coefficient

        ! Local declarations
        integer(int64) :: pair_key_words(3+2*max_orbitals), key_hash
        integer :: key_word_count, orbital_indices_by_slot(0:max_orbitals), orbital_slots_by_index(max_orbitals)
        integer :: bucket_index, cache_entry_index, first_cached_key_word_index, first_cached_term_index, &
            & computed_term_count, coefficient_term_index, orbital_label_index
        pair_count = pair_count + 1
        if (.not. reuse_cache_active) then
            cache_bypass_count = cache_bypass_count + 1
            call original_pair(bra_csf_index,ket_csf_index,bra_orbital_index,ket_orbital_index,scalar_coefficient)
            return
        end if
        call pair_key(bra_csf_index,ket_csf_index,pair_key_words,key_word_count,orbital_indices_by_slot, &
            & orbital_slots_by_index,key_hash)
        bucket_index = int(iand(key_hash,int(size(bucket_entry_indices)-1,int64))) + 1
        do
            cache_entry_index = bucket_entry_indices(bucket_index)
            if (cache_entry_index == 0) exit
            occupied_bucket_probe_count = occupied_bucket_probe_count + 1
            if (cache_entries(cache_entry_index)%key_hash == key_hash .and. &
                & cache_entries(cache_entry_index)%key_word_count == key_word_count) then
                first_cached_key_word_index = cache_entries(cache_entry_index)%first_key_word_index
                if (all(cached_key_words(first_cached_key_word_index:first_cached_key_word_index+key_word_count- &
                    & 1) == pair_key_words(1:key_word_count))) then
                    cache_hit_count = cache_hit_count + 1
                    bra_orbital_index = orbital_indices_by_slot(cache_entries(cache_entry_index)%bra_orbital_slot)
                    ket_orbital_index = orbital_indices_by_slot(cache_entries(cache_entry_index)%ket_orbital_slot)
                    scalar_coefficient = cache_entries(cache_entry_index)%scalar_coefficient
                    angular_coefficient_count = cache_entries(cache_entry_index)%term_count
                    do while (angular_buffer_capacity < angular_coefficient_count)
                        call manage_angular_coefficient_buffer(2, retained_terms=0)
                    end do
                    first_cached_term_index = cache_entries(cache_entry_index)%first_term_index
                    do coefficient_term_index = 1, angular_coefficient_count
                        do orbital_label_index = 1, 4
                            angular_coefficient_labels(orbital_label_index,coefficient_term_index) = &
                                & orbital_indices_by_slot(cached_term_labels(orbital_label_index, &
                                & first_cached_term_index+coefficient_term_index-1))
                        end do
                        angular_coefficient_labels(5,coefficient_term_index) = cached_term_labels(5, &
                            & first_cached_term_index+coefficient_term_index-1)
                        angular_coefficient_labels(6,coefficient_term_index) = 0
                        angular_coefficients(coefficient_term_index) = &
                            & cached_term_coefficients(first_cached_term_index+coefficient_term_index-1)
                    end do
                    return
                end if
            end if
            bucket_index = iand(bucket_index,size(bucket_entry_indices)-1) + 1
        end do
        cache_miss_count = cache_miss_count + 1
        call original_pair(bra_csf_index,ket_csf_index,bra_orbital_index,ket_orbital_index,scalar_coefficient)
        computed_term_count = angular_coefficient_count
        if (entry_count == size(cache_entries) .or. stored_key_word_count+key_word_count > size(cached_key_words) .or. &
            int(stored_term_count,int64)+computed_term_count > size(cached_term_coefficients,kind=int64)) then
            uncached_miss_count = uncached_miss_count + 1
            return
        end if
        ! A future kernel producing an orbital outside the occupied union falls
        ! back without caching. Never infer an extra mapping or recoupling phase.
        if (bra_orbital_index < 0 .or. bra_orbital_index > orbital_count .or. ket_orbital_index < 0 .or. ket_orbital_index > &
            & orbital_count) then
            uncached_miss_count = uncached_miss_count + 1
            return
        end if
        if (bra_orbital_index > 0) then
            if (orbital_slots_by_index(bra_orbital_index) == 0) then
                uncached_miss_count = uncached_miss_count + 1
                return
            end if
        end if
        if (ket_orbital_index > 0) then
            if (orbital_slots_by_index(ket_orbital_index) == 0) then
                uncached_miss_count = uncached_miss_count + 1
                return
            end if
        end if
        do coefficient_term_index = 1, computed_term_count
            do orbital_label_index = 1, 4
                if (angular_coefficient_labels(orbital_label_index,coefficient_term_index) < 1 .or. &
                    & angular_coefficient_labels(orbital_label_index,coefficient_term_index) > orbital_count) then
                    uncached_miss_count = uncached_miss_count + 1
                    return
                end if
                if (orbital_slots_by_index(angular_coefficient_labels(orbital_label_index,coefficient_term_index)) == 0) then
                    uncached_miss_count = uncached_miss_count + 1
                    return
                end if
            end do
        end do
        entry_count = entry_count + 1
        cache_entry_index = entry_count
        bucket_entry_indices(bucket_index) = cache_entry_index
        cache_entries(cache_entry_index)%key_hash = key_hash
        cache_entries(cache_entry_index)%first_key_word_index = stored_key_word_count+1
        cache_entries(cache_entry_index)%key_word_count = key_word_count
        cache_entries(cache_entry_index)%first_term_index = stored_term_count+1
        cache_entries(cache_entry_index)%term_count = computed_term_count
        cache_entries(cache_entry_index)%bra_orbital_slot = 0
        cache_entries(cache_entry_index)%ket_orbital_slot = 0
        if (bra_orbital_index > 0) cache_entries(cache_entry_index)%bra_orbital_slot = orbital_slots_by_index(bra_orbital_index)
        if (ket_orbital_index > 0) cache_entries(cache_entry_index)%ket_orbital_slot = orbital_slots_by_index(ket_orbital_index)
        cache_entries(cache_entry_index)%scalar_coefficient = scalar_coefficient
        cached_key_words(stored_key_word_count+1:stored_key_word_count+key_word_count) = pair_key_words(1:key_word_count)
        stored_key_word_count = stored_key_word_count + key_word_count
        do coefficient_term_index = 1, computed_term_count
            do orbital_label_index = 1, 4
                cached_term_labels(orbital_label_index,stored_term_count+coefficient_term_index) = &
                    & orbital_slots_by_index(angular_coefficient_labels(orbital_label_index,coefficient_term_index))
            end do
            cached_term_labels(5,stored_term_count+coefficient_term_index) = angular_coefficient_labels(5,coefficient_term_index)
            cached_term_coefficients(stored_term_count+coefficient_term_index) = angular_coefficients(coefficient_term_index)
        end do
        stored_term_count = stored_term_count + computed_term_count
    end subroutine load_reused_pair

    subroutine release_cache()
        if (allocated(cache_entries)) deallocate(cache_entries)
        if (allocated(bucket_entry_indices)) deallocate(bucket_entry_indices)
        if (allocated(cached_key_words)) deallocate(cached_key_words)
        if (allocated(cached_term_labels)) deallocate(cached_term_labels)
        if (allocated(cached_term_coefficients)) deallocate(cached_term_coefficients)
        reuse_cache_active = .false.
    end subroutine release_cache

    subroutine end_reuse_block(symmetry_block_index)
        ! Arguments
        use, intrinsic :: iso_fortran_env, only: output_unit
        integer, intent(in) :: symmetry_block_index

        ! Local declarations
        integer(int64) :: used_bytes
        used_bytes = fixed_bytes + entry_bytes*entry_count + 8_int64*stored_key_word_count + 28_int64*stored_term_count
        write (output_unit, "(a,i0)") "Angular reuse block ", symmetry_block_index
        write (output_unit, "(a,t22,a,i0)") "hits", "= ", cache_hit_count, "pairs", "= ", pair_count, &
            "cache reserved bytes", "= ", reserved_bytes
        if (report_open) then
            write(report_unit,'(I0,10(",",I0))') symmetry_block_index,pair_count,cache_hit_count,cache_miss_count, &
                & cache_bypass_count,uncached_miss_count, &
                entry_count,occupied_bucket_probe_count,reserved_bytes,used_bytes,byte_limit
            flush(report_unit)
        end if
        call release_cache()
    end subroutine end_reuse_block
end module rangular_reuse
