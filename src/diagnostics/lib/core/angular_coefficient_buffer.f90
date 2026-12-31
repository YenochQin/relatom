! The caller owns the active CSF pair. Only the observed build records its allocation.
module angular_coefficient_buffer
    use angular_buffer_storage, only: create_buffer, free_buffer, buffer_replacement, retained_size, &
        allocate_replacement, copy_terms, install_replacement, initial_capacity
    use angular_coefficient_buffer_state, only: angular_buffer_capacity
    use memory_ledger, only: memory_object
    use iso_fortran_env, only: int64
    implicit none (type, external)
    private
    public :: allocate_angular_buffer, grow_angular_buffer, release_angular_buffer
    type(memory_object) :: pairs
    integer :: pair_rank=-1,pair_block=0
contains

    subroutine allocate_angular_buffer(rank,block)
        integer, optional, intent(in) :: rank,block
        integer :: status
        if (present(rank).and.present(block)) then
            pair_rank=rank
            pair_block=block
            call pairs%request('pair_buffer',rank,block,32_int64*initial_capacity)
        end if
        call create_buffer(status)
        call pairs%acquire(status)
        if (status /= 0) error stop "Cannot allocate angular coefficient buffer"
    end subroutine

    subroutine grow_angular_buffer(retained_terms)
        integer, optional, intent(in) :: retained_terms
        integer :: status, used
        type(buffer_replacement) :: next
        type(memory_object) :: grown
        used = retained_size(retained_terms)
        if (pair_rank>=0) then
            call pairs%touch(32_int64*used)
            call grown%request('pair_buffer',pair_rank,pair_block,64_int64*angular_buffer_capacity,replacing=pairs)
        end if
        call allocate_replacement(next,status)
        call grown%acquire(status,promised=32_int64*used)
        if (status /= 0) error stop "Cannot grow angular coefficient buffer"
        call copy_terms(next,used)
        call grown%touch(32_int64*used)
        call install_replacement(next)
        call grown%move_to(pairs)
    end subroutine

    subroutine release_angular_buffer()
        call free_buffer()
        call pairs%release()
        pair_rank=-1
    end subroutine
end module angular_coefficient_buffer
