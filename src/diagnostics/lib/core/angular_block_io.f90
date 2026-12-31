module angular_block_io
    use iso_fortran_env, only: int32, int64
    use angular_dataset_files, only: angular_file
    use angular_sparse_storage, only: angular_sparse_block
    use angular_window_storage, only: load_window_block, resident_window
    use memory_ledger, only: memory_object
    use angular_window_storage, only: structure_bytes,reader_storage
    implicit none (type, external)
    private
    public :: reader_data, row_loan, connect_file, preload_block, activate_resident, stream_block
    public :: lend_rows, restore_rows, release_dataset
    type :: resident_block
        type(reader_storage) :: storage
        type(angular_sparse_block), allocatable :: structure
        type(resident_window), allocatable :: windows(:)
    end type

    type :: row_loan
        integer :: block = 0
        type(memory_object) :: storage
    end type

    type, extends(angular_file) :: reader_data
        type(reader_storage) :: streaming
        type(angular_sparse_block), allocatable :: current
        type(resident_block), allocatable :: resident(:)
        integer(int64) :: resident_bytes = 0
        integer :: block = 0
        integer(int64) :: sparse_bytes = 0, directory_bytes = 0
        integer(int64) :: reads = 0, payload_bytes = 0, unreported_directory_bytes = 0
    end type
contains
    subroutine connect_file(self,path,rank,ranks,maximum_blocks)
        class(reader_data), intent(inout) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: rank,ranks,maximum_blocks
        call self%angular_file%open(path,rank,ranks,maximum_blocks)
        self%sparse_bytes = 0
        self%directory_bytes = 0
        self%reads = 0
        self%payload_bytes = 0
        self%unreported_directory_bytes = 0
    end subroutine

    subroutine preload_block(self,block)
        class(reader_data), intent(inout) :: self
        integer, intent(in) :: block
        integer :: i
        integer(int64) :: cap
        cap=self%file%header%segment_capacity
        associate(cache=>self%resident(block),b=>self%file%blocks(block))
            call load_window_block(self%file,cache%structure,block,cache%windows,cache%storage)
            self%sparse_bytes = self%sparse_bytes+structure_bytes(self%file%header,b)
            self%directory_bytes = self%directory_bytes+(b%block_end-b%directory_offset)
            self%resident_bytes = self%resident_bytes+4*(b%local_columns+1+b%sparse_positions) &
                +(b%block_end-b%directory_offset)
            do i=1,size(cache%windows)
                associate(w=>cache%windows(i)%extent)
                    self%reads = self%reads+(w%records+cap-1)/cap
                    self%payload_bytes = self%payload_bytes+(w%after-w%payload)
                    self%directory_bytes = self%directory_bytes+(w%payload-w%directory)
                    self%resident_bytes = self%resident_bytes+12_int64*w%records+8_int64*w%groups
                end associate
            end do
        end associate
    end subroutine

    subroutine activate_resident(self,block)
        class(reader_data), intent(inout) :: self
        integer, intent(in) :: block
        ! Swap ownership without copying row arrays or the dictionary on each SCF pass.
        if (self%block/=0) then
            call move_alloc(self%current,self%resident(self%block)%structure)
            call self%resident(self%block)%storage%index%transfer()
            call self%resident(self%block)%storage%rows%transfer()
        end if
        call move_alloc(self%resident(block)%structure,self%current)
        call self%resident(block)%storage%index%transfer()
        call self%resident(block)%storage%rows%transfer()
    end subroutine

    subroutine stream_block(self,block)
        class(reader_data), intent(inout) :: self
        integer, intent(in) :: block
        self%current = self%file%blocks(block)
        call self%streaming%index%release()
        call self%streaming%rows%release()
        call load_window_block(self%file,self%current,block,storage=self%streaming)
        self%unreported_directory_bytes = self%current%block_end-self%current%directory_offset
        self%sparse_bytes = self%sparse_bytes+structure_bytes(self%file%header,self%current)
        self%directory_bytes = self%directory_bytes+self%unreported_directory_bytes
    end subroutine

    subroutine lend_rows(self,loan,rows)
        class(reader_data), intent(inout) :: self
        type(row_loan), intent(inout) :: loan
        integer(int32), allocatable, intent(inout) :: rows(:)
        loan%block=self%block
        call move_alloc(self%current%row_indices,rows)
        if (allocated(self%resident)) then
            call self%resident(self%block)%storage%rows%move_to(loan%storage)
        else
            call self%streaming%rows%move_to(loan%storage)
        end if
    end subroutine

    subroutine restore_rows(self,loan,rows)
        class(reader_data), intent(inout) :: self
        type(row_loan), intent(inout) :: loan
        integer(int32), allocatable, intent(inout) :: rows(:)
        call move_alloc(rows,self%current%row_indices)
        if (allocated(self%resident)) then
            call loan%storage%move_to(self%resident(self%block)%storage%rows)
        else
            call loan%storage%move_to(self%streaming%rows)
        end if
        loan%block=0
    end subroutine

    subroutine release_dataset(self)
        class(reader_data), intent(inout) :: self
        call self%angular_file%close()
        if (allocated(self%current)) deallocate(self%current)
        call self%streaming%index%release()
        call self%streaming%rows%release()
        if (allocated(self%resident)) deallocate(self%resident)
        self%resident_bytes = 0
    end subroutine
end module angular_block_io
