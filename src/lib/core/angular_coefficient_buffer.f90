module angular_coefficient_buffer
    use angular_buffer_storage, only: create_buffer, release_angular_buffer => free_buffer, buffer_replacement, &
        allocate_replacement, copy_terms, install_replacement, retained_size
    implicit none (type, external)
    private
    public :: allocate_angular_buffer, grow_angular_buffer, release_angular_buffer
contains
    subroutine allocate_angular_buffer()
        integer :: status
        call create_buffer(status)
        if (status /= 0) error stop "Cannot allocate angular coefficient buffer"
    end subroutine

    subroutine grow_angular_buffer(retained_terms)
        integer, optional, intent(in) :: retained_terms
        integer :: status, used
        type(buffer_replacement) :: next
        used = retained_size(retained_terms)
        call allocate_replacement(next,status)
        if (status /= 0) error stop "Cannot grow angular coefficient buffer"
        call copy_terms(next,used)
        call install_replacement(next)
    end subroutine
end module angular_coefficient_buffer
