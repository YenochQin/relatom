! MPI streams the active block. Serial MCDHF can preload every block and close the input.
module angular_reader
    use iso_fortran_env, only: int32, int64, real64
    use angular_block_io
    use angular_sparse_storage
    use input_error_handling, only: fail_file_io
    use angular_dataset_files, only: angular_threshold, decode_mcp_label
    implicit none (type, external)
    private
    public :: angular_dataset, row_loan, angular_threshold, decode_mcp_label

    type, extends(reader_data) :: angular_dataset
        logical, private :: lent = .false.
    contains
        procedure :: open => open_dataset
        procedure :: preload
        procedure :: select_block
        procedure :: borrow_row_indices
        procedure :: return_row_indices
        procedure :: borrowed_bytes
        procedure :: close => close_dataset
    end type
contains
    subroutine open_dataset(self, path, rank, ranks, maximum_blocks)
        class(angular_dataset), intent(inout) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: rank, ranks, maximum_blocks
        if (self%file%unit/=-1 .or. allocated(self%resident)) call self%close()
        call connect_file(self,path,rank,ranks,maximum_blocks)
        self%block = 0
    end subroutine

    subroutine preload(self)
        class(angular_dataset), intent(inout) :: self
        integer :: block,status
        character(512) :: message

        if (self%file%unit==-1 .or. self%block/=0 .or. self%file%header%rank_count/=1) &
            call fail_file_io("Angular preload",0,"Expected a newly opened serial dataset")
        allocate(self%resident(size(self%file%blocks)),stat=status)
        if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate block table")
        do block=1,size(self%resident)
            associate(cache=>self%resident(block),b=>self%file%blocks(block))
                allocate(cache%structure,source=b,stat=status)
                if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate block structure",block)
                call preload_block(self,block)
            end associate
        end do
        call close_angular_sparse_file(self%file,status,message)
        if (status/=0) call fail_file_io("Close preloaded angular dataset",status,message)
    end subroutine

    subroutine select_block(self, block)
        class(angular_dataset), intent(inout) :: self
        integer, intent(in) :: block
        if (self%lent) call fail_file_io("Select angular block",0,"Row indices still on loan",block)
        if (block < 1 .or. block > size(self%file%blocks)) call fail_file_io("Select angular block",0,"Bad block",block)
        if (self%block == block) return
        if (allocated(self%resident)) then
            call activate_resident(self,block)
            self%block = block
            return
        end if
        call stream_block(self,block)
        self%block = block
    end subroutine

    ! The explicit int32 allocatable interface also checks the solver's index
    ! kind at compile time. An empty rank lends an allocated zero-size array.
    subroutine borrow_row_indices(self,block,rows,loan)
        class(angular_dataset), intent(inout) :: self
        integer, intent(in) :: block
        integer(int32), allocatable, intent(inout) :: rows(:)
        type(row_loan), intent(inout) :: loan

        if (block<1 .or. self%block/=block .or. .not.allocated(self%current) .or. self%lent .or. &
            allocated(rows) .or. loan%block/=0) call fail_file_io("Borrow angular rows",0,"Invalid row loan",block)
        if (.not.allocated(self%current%row_indices)) call fail_file_io("Borrow angular rows",0,"Missing rows",block)
        if (size(self%current%row_indices,kind=int64)/=self%current%sparse_positions) &
            call fail_file_io("Borrow angular rows",0,"Wrong row count",block)
        call lend_rows(self,loan,rows)
        self%lent=.true.
    end subroutine

    subroutine return_row_indices(self,block,rows,loan)
        class(angular_dataset), intent(inout) :: self
        integer, intent(in) :: block
        integer(int32), allocatable, intent(inout) :: rows(:)
        type(row_loan), intent(inout) :: loan

        if (.not.self%lent .or. self%block/=block .or. loan%block/=block .or. &
            .not.allocated(self%current) .or. .not.allocated(rows)) &
            call fail_file_io("Return angular rows",0,"Invalid row return",block)
        if (allocated(self%current%row_indices) .or. size(rows,kind=int64)/=self%current%sparse_positions) &
            call fail_file_io("Return angular rows",0,"Inconsistent borrowed rows",block)
        call restore_rows(self,loan,rows)
        self%lent=.false.
    end subroutine

    pure integer(int64) function borrowed_bytes(self) result(bytes)
        class(angular_dataset), intent(in) :: self
        bytes=0
        if (self%lent) bytes=4_int64*self%current%sparse_positions
    end function

    subroutine close_dataset(self)
        class(angular_dataset), intent(inout) :: self
        if (self%lent) call fail_file_io("Close angular dataset",0,"Row indices still on loan",self%block)
        call release_dataset(self)
        self%block = 0
    end subroutine
end module angular_reader
