module rangular_reuse
    use iso_fortran_env, only: real64
    use angular_pair_cache, only: configure_angular_reuse, reuse_requested, pair_lookup, &
        prepare_lookup, find_entry, resolve_pair, begin_reuse_block, end_reuse_block
    implicit none (type, external)
    private
    public :: configure_angular_reuse, begin_reuse_block, end_reuse_block, load_reused_pair, reuse_requested
contains
    subroutine load_reused_pair(column,row,a,b,scalar)
        integer, intent(in) :: column,row
        integer, intent(out) :: a,b
        real(real64), intent(out) :: scalar
        type(pair_lookup) :: lookup
        call prepare_lookup(column,row,lookup)
        call find_entry(lookup)
        call resolve_pair(lookup,column,row,a,b,scalar)
    end subroutine
end module rangular_reuse
