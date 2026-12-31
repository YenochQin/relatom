! Keep column ends for the block and just the pending window of rows.
module angular_column_storage
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: column_storage

    type :: column_storage
        integer, allocatable :: ends(:), rows(:)
        integer :: rank, ranks, block_index, completed = 0, previous_row = 0, count = 0, pending = 0
    contains
        procedure :: allocate_columns
        procedure :: initialize
        procedure :: release
        procedure :: append
        procedure :: finish
        procedure, private :: fail
    end type
contains
    subroutine fail(self, operation, status, message)
        class(column_storage), intent(in) :: self
        character(*), intent(in) :: operation, message
        integer, intent(in) :: status
        character(128) :: context
        write(context,'(a,2(a,i0))') operation," channel=30 rank=",self%rank," rows=",self%count
        call fail_file_io(trim(context),status,message,self%block_index)
    end subroutine

    subroutine initialize(self, block_index, rank, ranks, csf_count, capacity)
        class(column_storage), intent(out) :: self
        integer, intent(in) :: block_index, rank, ranks, csf_count, capacity
        integer :: columns, status
        character(256) :: message
        self%rank = rank
        self%ranks = ranks
        self%block_index = block_index
        if (rank < 0 .or. rank >= ranks .or. capacity < 1) &
            call self%fail("Initialize",0,"Invalid layout")
        columns = 0
        if (rank < csf_count) columns = 1+(csf_count-rank-1)/ranks
        call self%allocate_columns(columns,capacity,status,message)
        if (status /= 0) call self%fail("Allocate",status,message)
    end subroutine

    subroutine allocate_columns(self,columns,capacity,status,message)
        class(column_storage), intent(inout) :: self
        integer, intent(in) :: columns,capacity
        integer, intent(out) :: status
        character(*), intent(out) :: message
        allocate(self%ends(columns),self%rows(capacity),stat=status,errmsg=message)
    end subroutine

    subroutine release(self)
        class(column_storage), intent(inout) :: self
        deallocate(self%ends,self%rows)
    end subroutine

    subroutine append(self, column, row, position)
        class(column_storage), intent(inout) :: self
        integer, intent(in) :: column, row, position
        if (self%count >= huge(0)-1 .or. position /= self%count+1 .or. self%completed >= size(self%ends)) &
            call self%fail("Append",0,"Invalid position")
        if (column /= self%rank+1+self%completed*self%ranks .or. row <= self%previous_row .or. row > column) &
            call self%fail("Append",0,"Invalid column or row order")
        if (self%pending == size(self%rows)) call self%fail("Append",0,"Sparse row capacity exceeded")
        self%pending = self%pending+1
        self%rows(self%pending) = row
        self%count = position
        self%previous_row = row
        if (row == column) then
            self%completed = self%completed+1
            self%ends(self%completed) = position
            self%previous_row = 0
        end if
    end subroutine

    subroutine finish(self, expected)
        class(column_storage), intent(inout) :: self
        integer, intent(in) :: expected
        if (self%completed /= size(self%ends) .or. self%count /= expected .or. self%previous_row /= 0) &
            call self%fail("Finish columns",0,"Incomplete block or missing diagonal")
    end subroutine
end module angular_column_storage
