module angular_block_io
    use iso_fortran_env, only: int32, int64
    use angular_dataset_files, only: angular_file
    use angular_sparse_storage, only: angular_sparse_block
    use angular_window_storage, only: load_window_block, resident_window
    implicit none (type, external)
    private
    public :: reader_data, row_loan, connect_file, preload_block, activate_resident, stream_block
    public :: lend_rows, restore_rows, release_dataset
    type :: resident_block
        type(angular_sparse_block), allocatable :: structure
        type(resident_window), allocatable :: windows(:)
    end type

    type :: row_loan
        integer :: block = 0
    end type

    type, extends(angular_file) :: reader_data
        type(angular_sparse_block), allocatable :: current
        type(resident_block), allocatable :: resident(:)
        integer(int64) :: resident_bytes = 0
        integer :: block = 0
    end type
contains
    subroutine connect_file(self,path,rank,ranks,maximum_blocks)
        class(reader_data), intent(inout) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: rank,ranks,maximum_blocks
        call self%angular_file%open(path,rank,ranks,maximum_blocks)
    end subroutine

    subroutine preload_block(self,block)
        class(reader_data), intent(inout) :: self
        integer, intent(in) :: block
        integer :: i
        associate(cache=>self%resident(block),b=>self%file%blocks(block))
            call load_window_block(self%file,cache%structure,block,cache%windows)
            self%resident_bytes = self%resident_bytes+4*(b%local_columns+1+b%sparse_positions) &
                +(b%block_end-b%directory_offset)
            do i=1,size(cache%windows)
                associate(w=>cache%windows(i)%extent)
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
        end if
        call move_alloc(self%resident(block)%structure,self%current)
    end subroutine

    subroutine stream_block(self,block)
        class(reader_data), intent(inout) :: self
        integer, intent(in) :: block
        self%current = self%file%blocks(block)
        call load_window_block(self%file,self%current,block)
    end subroutine

    subroutine lend_rows(self,loan,rows)
        class(reader_data), intent(inout) :: self
        type(row_loan), intent(inout) :: loan
        integer(int32), allocatable, intent(inout) :: rows(:)
        loan%block=self%block
        call move_alloc(self%current%row_indices,rows)
    end subroutine

    subroutine restore_rows(self,loan,rows)
        class(reader_data), intent(inout) :: self
        type(row_loan), intent(inout) :: loan
        integer(int32), allocatable, intent(inout) :: rows(:)
        call move_alloc(rows,self%current%row_indices)
        loan%block=0
    end subroutine

    subroutine release_dataset(self)
        class(reader_data), intent(inout) :: self
        call self%angular_file%close()
        if (allocated(self%current)) deallocate(self%current)
        if (allocated(self%resident)) deallocate(self%resident)
        self%resident_bytes = 0
    end subroutine
end module angular_block_io
