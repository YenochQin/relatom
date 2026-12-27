! Both writers reserve the column table and stream rows into the unpublished file.
module angular_columns
    use iso_fortran_env, only: int64
    use binary_stream_codec, only: read_i32_at
    use binary_stream_writer, only: stream_writer, require_stream
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: sparse_columns, serial_fits

    type :: sparse_columns
        integer, allocatable :: ends(:), rows(:)
        integer :: rank, ranks, block_index, completed = 0, previous_row = 0, count = 0, pending = 0
        type(stream_writer), pointer :: output => null()
        integer(int64) :: row_start = 0
    contains
        procedure :: initialize
        procedure :: append
        procedure :: restore_prefix
        procedure :: finish
        procedure, private :: flush_rows
        procedure, private :: fail
    end type
contains
    logical function serial_fits(csf_count, limit)
        integer, intent(in) :: csf_count, limit
        serial_fits = int(csf_count,int64)*(csf_count+1_int64)/2 <= limit
    end function

    subroutine fail(self, operation, status, message)
        class(sparse_columns), intent(in) :: self
        character(*), intent(in) :: operation, message
        integer, intent(in) :: status
        character(128) :: context
        write(context,'(a,2(a,i0))') operation," channel=30 rank=",self%rank," rows=",self%count
        if (associated(self%output)) call self%output%abort()
        call fail_file_io(trim(context),status,message,self%block_index)
    end subroutine

    subroutine initialize(self, block_index, rank, ranks, csf_count, capacity, output, start)
        class(sparse_columns), intent(out) :: self
        integer, intent(in) :: block_index, rank, ranks, csf_count, capacity
        type(stream_writer), optional, target, intent(inout) :: output
        integer(int64), optional, intent(in) :: start
        integer :: columns, status
        character(256) :: message
        self%rank = rank
        self%ranks = ranks
        self%block_index = block_index
        if (rank < 0 .or. rank >= ranks .or. capacity < 1 .or. (present(output) .neqv. present(start))) &
            call self%fail("Initialize",0,"Invalid layout")
        columns = 0
        if (rank < csf_count) columns = 1+(csf_count-rank-1)/ranks
        allocate(self%ends(columns),self%rows(capacity),stat=status,errmsg=message)
        if (status /= 0) call self%fail("Allocate",status,message)
        if (present(output)) then
            self%output => output
            if (start < 1 .or. start > huge(start)-4_int64*(columns+int(huge(0),int64))) &
                call self%fail("Initialize",0,"Invalid stream offset")
            self%row_start = start + 4_int64*columns
        end if
    end subroutine

    subroutine append(self, column, row, position)
        class(sparse_columns), intent(inout) :: self
        integer, intent(in) :: column, row, position
        if (self%count >= huge(0)-1 .or. position /= self%count+1 .or. self%completed >= size(self%ends)) &
            call self%fail("Append",0,"Invalid position")
        if (column /= self%rank+1+self%completed*self%ranks .or. row <= self%previous_row .or. row > column) &
            call self%fail("Append",0,"Invalid column or row order")
        if (self%pending == size(self%rows)) call self%flush_rows()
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

    subroutine flush_rows(self)
        class(sparse_columns), intent(inout) :: self
        if (.not.associated(self%output)) call self%fail("Append",0,"Sparse row capacity exceeded")
        if (self%pending == 0) return
        ! Plan 0024 [pool-spill] Traversal also writes sparse rows to the staged shard.
        ! These bytes are outside sort_pool_batch and can share the same writeback domain.
        call self%output%seek(self%row_start-1+4_int64*(self%count-self%pending))
        call self%output%append(self%rows(:self%pending))
        call require_stream(self%output)
        self%pending = 0
    end subroutine

    subroutine restore_prefix(self, unit, start, columns, row_count)
        class(sparse_columns), intent(inout) :: self
        integer, intent(in) :: unit
        integer(int64), intent(in) :: start, columns, row_count
        integer :: status, local, column, n, i, previous
        integer(int64) :: offset
        character(256) :: message
        if (columns < 0 .or. columns > size(self%ends) .or. row_count < columns .or. row_count >= huge(0) &
            .or. self%count /= 0) call self%fail("Restore prefix",0,"Invalid prefix dimensions")
        if (columns > 0) then
            call read_i32_at(unit,start-1,self%ends(:columns),status,message)
            if (status /= 0) call self%fail("Read prefix ends",status,message)
        end if
        previous = 0
        do local = 1, int(columns)
            if (self%ends(local) <= previous) call self%fail("Restore prefix",0,"Invalid prefix ends")
            previous = self%ends(local)
        end do
        if (previous /= row_count) call self%fail("Restore prefix",0,"Invalid prefix row count")
        offset = start + 4*columns
        do while (self%count < row_count)
            n = int(min(row_count-self%count,size(self%rows,kind=int64)))
            call read_i32_at(unit,offset-1+4_int64*self%count,self%rows(:n),status,message)
            if (status /= 0) call self%fail("Read prefix rows",status,message)
            do i = 1, n
                column = self%rank+1+self%completed*self%ranks
                if (self%rows(i) <= self%previous_row .or. self%rows(i) > column .or. &
                    ((self%rows(i) == column) .neqv. (self%count+i == self%ends(self%completed+1)))) &
                    call self%fail("Restore prefix",0,"Invalid prefix row or diagonal")
                self%previous_row = self%rows(i)
                if (self%previous_row == column) then
                    self%completed = self%completed+1
                    self%previous_row = 0
                end if
            end do
            self%count = self%count+n
            self%pending = n
            call self%flush_rows()
        end do
    end subroutine

    subroutine finish(self, expected)
        class(sparse_columns), intent(inout) :: self
        integer, intent(in) :: expected
        if (self%completed /= size(self%ends) .or. self%count /= expected .or. self%previous_row /= 0) &
            call self%fail("Finish columns",0,"Incomplete block or missing diagonal")
        if (self%row_start /= 0) call self%flush_rows()
    end subroutine
end module angular_columns
