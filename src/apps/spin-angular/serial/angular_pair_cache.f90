! Cache scalar and Coulomb contributions for matching CSF pairs within a block.
! Replay the kernel's coefficient order using the current pair's orbital indices.
module angular_pair_cache
    ! Module dependencies
    use iso_fortran_env, only: int64
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: orbital_count, csf_subshell_occupations, orbital_kappa
    use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes, csf_total_j_slot, csf_parity_slot
    use angular_coefficient_buffer_state, only: &
        angular_coefficient_count, angular_buffer_capacity, angular_coefficient_labels, angular_coefficients
    use angular_pair_kernels, only: scalar_pair, coulomb_pair
    use angular_coefficient_buffer, only: grow_angular_buffer
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_angular_reuse, begin_reuse_block, end_reuse_block, reuse_requested
    public :: prepare_lookup, find_entry, resolve_pair, bucket_entry_indices
    public :: pair_count, cache_hit_count, entry_count, reserved_bytes, fixed_bytes, entry_bytes
    public :: stored_key_word_count, stored_term_count, byte_limit

    ! Derived types
    type :: pair_entry
        ! Components
        integer(int64) :: key_hash
        integer :: first_key_word_index, key_word_count, first_term_index, term_count, bra_orbital_slot, ket_orbital_slot
        real(real64) :: scalar_coefficient
    end type pair_entry

    ! A lookup owns only the key and the orbital mapping for the current pair.
    ! Bucket zero bypasses storage when the allocation could not be made.
    type, public :: pair_lookup
        integer(int64) :: words(3+2*max_orbitals), hash
        integer :: length, orbitals(0:max_orbitals), slots(max_orbitals)
        integer :: bucket,entry
    end type

    ! Module state
    type(pair_entry), allocatable :: cache_entries(:)
    integer, allocatable, protected :: bucket_entry_indices(:)
    integer, allocatable :: cached_term_labels(:,:)
    integer(int64), allocatable :: cached_key_words(:)
    real(real64), allocatable :: cached_term_coefficients(:)
    integer, protected :: entry_count, stored_key_word_count, stored_term_count
    integer(int64), protected :: byte_limit = 0, reserved_bytes, fixed_bytes, entry_bytes
    integer(int64), protected :: pair_count, cache_hit_count
    logical :: reuse_cache_active = .false.
    logical, protected :: reuse_requested = .false.
contains
    subroutine configure_angular_reuse(memory_mib)
        ! Arguments
        integer, intent(in) :: memory_mib
        byte_limit = int(memory_mib,int64)*1048576_int64
        reuse_requested = memory_mib > 0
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
        pair_count = 0
        cache_hit_count = 0
        entry_count = 0
        stored_key_word_count = 0
        stored_term_count = 0
        reserved_bytes = 0
        fixed_bytes = 0
        entry_bytes = storage_size(entry_size_sample,kind=int64)/8
        reuse_cache_active = .false.
        if (.not. reuse_requested) return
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
        bra_orbital_index = 0
        ket_orbital_index = 0
        shell_coefficients = 0
        if (bra_csf_index /= ket_csf_index) call scalar_pair(bra_csf_index,ket_csf_index, &
            & bra_orbital_index,ket_orbital_index, &
            & shell_coefficients)
        ! The scalar kernel can return before assigning the other outputs when orbital_a is zero.
        scalar_coefficient = 0
        if (bra_orbital_index /= 0) then
            if (bra_orbital_index /= ket_orbital_index) scalar_coefficient = shell_coefficients(1)
        else
            ket_orbital_index = 0
        end if
        call coulomb_pair(bra_csf_index,ket_csf_index)
    end subroutine original_pair

    subroutine prepare_lookup(bra,ket,lookup)
        integer, intent(in) :: bra,ket
        type(pair_lookup), intent(out) :: lookup
        pair_count = pair_count+1
        lookup%bucket = 0
        lookup%entry = 0
        if (.not.reuse_cache_active) return
        call pair_key(bra,ket,lookup%words,lookup%length,lookup%orbitals,lookup%slots,lookup%hash)
        lookup%bucket = int(iand(lookup%hash,int(size(bucket_entry_indices)-1,int64))) + 1
    end subroutine

    subroutine find_entry(lookup)
        type(pair_lookup), intent(inout) :: lookup
        integer :: first
        if (lookup%bucket == 0) return
        do
            lookup%entry = bucket_entry_indices(lookup%bucket)
            if (lookup%entry == 0) return
            associate(entry=>cache_entries(lookup%entry))
                if (entry%key_hash == lookup%hash .and. entry%key_word_count == lookup%length) then
                    first = entry%first_key_word_index
                    if (all(cached_key_words(first:first+lookup%length-1) == lookup%words(:lookup%length))) return
                end if
            end associate
            lookup%bucket = iand(lookup%bucket,size(bucket_entry_indices)-1)+1
        end do
    end subroutine

    subroutine resolve_pair(lookup,bra_csf_index,ket_csf_index,bra_orbital_index,ket_orbital_index,scalar_coefficient)
        type(pair_lookup), intent(in) :: lookup
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer, intent(out) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(out) :: scalar_coefficient
        integer :: cache_entry_index,first_cached_term_index,computed_term_count,coefficient_term_index,orbital_label_index

        cache_entry_index = lookup%entry
        if (cache_entry_index /= 0) then
            cache_hit_count = cache_hit_count + 1
            bra_orbital_index = lookup%orbitals(cache_entries(cache_entry_index)%bra_orbital_slot)
            ket_orbital_index = lookup%orbitals(cache_entries(cache_entry_index)%ket_orbital_slot)
            scalar_coefficient = cache_entries(cache_entry_index)%scalar_coefficient
            angular_coefficient_count = cache_entries(cache_entry_index)%term_count
            do while (angular_buffer_capacity < angular_coefficient_count)
                call grow_angular_buffer(retained_terms=0)
            end do
            first_cached_term_index = cache_entries(cache_entry_index)%first_term_index
            do coefficient_term_index = 1, angular_coefficient_count
                do orbital_label_index = 1, 4
                    angular_coefficient_labels(orbital_label_index,coefficient_term_index) = &
                        & lookup%orbitals(cached_term_labels(orbital_label_index, &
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
        call original_pair(bra_csf_index,ket_csf_index,bra_orbital_index,ket_orbital_index,scalar_coefficient)
        if (lookup%bucket == 0) return
        computed_term_count = angular_coefficient_count
        if (entry_count == size(cache_entries) .or. stored_key_word_count+lookup%length > size(cached_key_words) .or. &
            int(stored_term_count,int64)+computed_term_count > size(cached_term_coefficients,kind=int64)) then
            return
        end if
        ! A future kernel producing an orbital outside the occupied union falls
        ! back without caching. Never infer an extra mapping or recoupling phase.
        if (bra_orbital_index < 0 .or. bra_orbital_index > orbital_count .or. ket_orbital_index < 0 .or. ket_orbital_index > &
            & orbital_count) then
            return
        end if
        if (bra_orbital_index > 0) then
            if (lookup%slots(bra_orbital_index) == 0) then
                return
            end if
        end if
        if (ket_orbital_index > 0) then
            if (lookup%slots(ket_orbital_index) == 0) then
                return
            end if
        end if
        do coefficient_term_index = 1, computed_term_count
            do orbital_label_index = 1, 4
                if (angular_coefficient_labels(orbital_label_index,coefficient_term_index) < 1 .or. &
                    & angular_coefficient_labels(orbital_label_index,coefficient_term_index) > orbital_count) then
                    return
                end if
                if (lookup%slots(angular_coefficient_labels(orbital_label_index,coefficient_term_index)) == 0) then
                    return
                end if
            end do
        end do
        entry_count = entry_count + 1
        cache_entry_index = entry_count
        bucket_entry_indices(lookup%bucket) = cache_entry_index
        cache_entries(cache_entry_index)%key_hash = lookup%hash
        cache_entries(cache_entry_index)%first_key_word_index = stored_key_word_count+1
        cache_entries(cache_entry_index)%key_word_count = lookup%length
        cache_entries(cache_entry_index)%first_term_index = stored_term_count+1
        cache_entries(cache_entry_index)%term_count = computed_term_count
        cache_entries(cache_entry_index)%bra_orbital_slot = 0
        cache_entries(cache_entry_index)%ket_orbital_slot = 0
        if (bra_orbital_index > 0) cache_entries(cache_entry_index)%bra_orbital_slot = lookup%slots(bra_orbital_index)
        if (ket_orbital_index > 0) cache_entries(cache_entry_index)%ket_orbital_slot = lookup%slots(ket_orbital_index)
        cache_entries(cache_entry_index)%scalar_coefficient = scalar_coefficient
        cached_key_words(stored_key_word_count+1:stored_key_word_count+lookup%length) = lookup%words(1:lookup%length)
        stored_key_word_count = stored_key_word_count + lookup%length
        do coefficient_term_index = 1, computed_term_count
            do orbital_label_index = 1, 4
                cached_term_labels(orbital_label_index,stored_term_count+coefficient_term_index) = &
                    & lookup%slots(angular_coefficient_labels(orbital_label_index,coefficient_term_index))
            end do
            cached_term_labels(5,stored_term_count+coefficient_term_index) = angular_coefficient_labels(5,coefficient_term_index)
            cached_term_coefficients(stored_term_count+coefficient_term_index) = angular_coefficients(coefficient_term_index)
        end do
        stored_term_count = stored_term_count + computed_term_count
    end subroutine resolve_pair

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
        write (output_unit, "(a,i0)") "Angular reuse block ", symmetry_block_index
        write (output_unit, "(a,t22,a,i0)") "hits", "= ", cache_hit_count, "pairs", "= ", pair_count, &
            "cache reserved bytes", "= ", reserved_bytes
        call release_cache()
    end subroutine end_reuse_block
end module angular_pair_cache
