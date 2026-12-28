! Allocate, grow, or release the shared buffer for angular coefficient values and labels.
module angular_coefficient_buffer
    use memory_ledger, only: memory_object
    use iso_fortran_env, only: int64
    implicit none (type, external)

    ! Module interface
    private
    public :: manage_angular_coefficient_buffer
    type(memory_object) :: pairs
    integer :: pair_rank=-1,pair_block=0
contains
    subroutine manage_angular_coefficient_buffer(buffer_operation, retained_terms,rank,block)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit

        use angular_coefficient_buffer_state,       only: angular_coefficient_labels, angular_coefficients, angular_buffer_capacity
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: buffer_operation
        integer, optional, intent(in) :: retained_terms,rank,block
        type(memory_object) :: grown

        ! Local declarations
        integer :: storage_status
        integer :: new_buffer_capacity, used
        integer, allocatable :: new_labels(:,:)
        real(real64), allocatable :: new_coefficients(:)
        select case (buffer_operation)
        case (1)
            angular_buffer_capacity = 10
            if (present(rank).and.present(block)) then
                pair_rank=rank
                pair_block=block
                call pairs%request('pair_buffer',rank,block,32_int64*angular_buffer_capacity)
            end if
            allocate(angular_coefficient_labels(6, angular_buffer_capacity), stat=storage_status)
            if (storage_status /= 0) then
                call pairs%release()
                error stop "manage_angular_coefficient_buffer: cannot allocate angular_coefficient_labels"
            end if
            allocate(angular_coefficients(angular_buffer_capacity), stat=storage_status)
            call pairs%acquire(storage_status)
            if (storage_status /= 0) error stop "manage_angular_coefficient_buffer: cannot allocate angular_coefficients"
        case (2)
            new_buffer_capacity = angular_buffer_capacity + angular_buffer_capacity
            used = angular_buffer_capacity
            if (present(retained_terms)) used = retained_terms
            if (pair_rank>=0) then
                call pairs%touch(32_int64*used)
                call grown%request('pair_buffer',pair_rank,pair_block,32_int64*new_buffer_capacity,replacing=pairs)
            end if
            allocate(new_labels(6,new_buffer_capacity), new_coefficients(new_buffer_capacity))
            call grown%acquire(0,promised=32_int64*used)
            new_labels(:, :used) = angular_coefficient_labels(:, :used)
            new_coefficients(:used) = angular_coefficients(:used)
            call grown%touch(32_int64*used)
            call move_alloc(new_labels, angular_coefficient_labels)
            call move_alloc(new_coefficients, angular_coefficients)
            call grown%move_to(pairs)
            angular_buffer_capacity = new_buffer_capacity
        case (3)
            if (allocated(angular_coefficient_labels)) then
                deallocate(angular_coefficient_labels)
            else
                write(error_unit,'(a)') "manage_angular_coefficient_buffer: angular_coefficient_labels is not allocated"
            end if
            if (allocated(angular_coefficients)) then
                deallocate(angular_coefficients)
            else
                write(error_unit,'(a)') "manage_angular_coefficient_buffer: angular_coefficients is not allocated"
            end if
            call pairs%release()
            pair_rank=-1
        case default
            write (error_unit, *) "manage_angular_coefficient_buffer: Invalid buffer_operation = ", buffer_operation
            stop
        end select
        return
    end subroutine manage_angular_coefficient_buffer
end module angular_coefficient_buffer
