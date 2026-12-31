module angular_columns
    use iso_fortran_env, only: int64
    use angular_column_storage, only: column_storage
    use memory_ledger, only: memory_object
    implicit none (type, external)
    private
    type, public, extends(column_storage) :: sparse_columns
        type(memory_object) :: storage
    contains
        procedure :: allocate_columns
        procedure :: release
    end type
contains
    subroutine allocate_columns(self,columns,capacity,status,message)
        class(sparse_columns), intent(inout) :: self
        integer, intent(in) :: columns,capacity
        integer, intent(out) :: status
        character(*), intent(out) :: message
        call self%storage%request('columns',self%rank,self%block_index,4_int64*columns+4_int64*capacity)
        call self%column_storage%allocate_columns(columns,capacity,status,message)
        call self%storage%acquire(status)
    end subroutine

    subroutine release(self)
        class(sparse_columns), intent(inout) :: self
        call self%column_storage%release()
        call self%storage%release()
    end subroutine
end module angular_columns
