module rangular_reuse
    use iso_fortran_env, only: real64
    use angular_pair_cache, only: configure_angular_reuse, reuse_requested, pair_lookup, &
        prepare_lookup, find_entry, resolve_pair, begin_block => begin_reuse_block, end_block => end_reuse_block
    use angular_pair_cache, only: bucket_entry_indices,pair_count,cache_hit_count,entry_count,reserved_bytes, &
        fixed_bytes,entry_bytes,stored_key_word_count,stored_term_count,byte_limit
    use iso_fortran_env, only: int64
    use angular_cache_statistics, only: probes,bypasses,report_cache
    use angular_pair_operations, only: timing
    use rangular_profile, only: stage_clock,detailed_stage_timing
    implicit none (type, external)
    private
    public :: configure_angular_reuse, begin_reuse_block, end_reuse_block, load_reused_pair, reuse_requested
contains
    subroutine begin_reuse_block()
        probes = 0
        bypasses = 0
        call begin_block()
    end subroutine

    subroutine load_reused_pair(column,row,a,b,scalar)
        integer, intent(in) :: column,row
        integer, intent(out) :: a,b
        real(real64), intent(out) :: scalar
        type(pair_lookup) :: lookup
        integer(int64) :: started
        integer :: first

        if (detailed_stage_timing) started=stage_clock()
        call prepare_lookup(column,row,lookup)
        first = lookup%bucket
        call find_entry(lookup)
        if (first == 0) then
            bypasses = bypasses+1
        else
            probes = probes+modulo(lookup%bucket-first,size(bucket_entry_indices))
            if (lookup%entry /= 0) probes = probes+1
        end if
        call resolve_pair(lookup,column,row,a,b,scalar)
        if (detailed_stage_timing) call timing%reuse_cache%add(started)
    end subroutine

    subroutine end_reuse_block(symmetry_block_index)
        integer, intent(in) :: symmetry_block_index
        call report_cache(symmetry_block_index,pair_count,cache_hit_count,entry_count,reserved_bytes, &
            fixed_bytes+entry_bytes*entry_count+8_int64*stored_key_word_count+28_int64*stored_term_count,byte_limit)
        call end_block(symmetry_block_index)
    end subroutine
end module rangular_reuse
