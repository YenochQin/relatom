! MPI streams the active block. Serial MCDHF can preload every block and close the input.
module angular_reader
    use iso_fortran_env, only: int32, int64, real64
    use memory_ledger, only: memory_object
    use angular_sparse_storage
    use angular_window_storage, only: load_window_block, structure_bytes, resident_window, reader_storage
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix, max_orbitals
    implicit none (type, external)
    private
    public :: angular_dataset, angular_threshold, decode_mcp_label
    real(real64), parameter :: angular_threshold = 1.0e-10_real64

    type :: resident_block
        type(reader_storage) :: storage
        type(angular_sparse_block), allocatable :: structure
        type(resident_window), allocatable :: windows(:)
    end type

    type, public :: row_loan
        private
        integer :: block = 0
        type(memory_object) :: storage
    end type

    type :: angular_dataset
        type(angular_sparse_file) :: file
        type(reader_storage) :: streaming
        type(angular_sparse_block), allocatable :: current
        type(resident_block), allocatable :: resident(:)
        integer(int64) :: resident_bytes = 0
        character(64) :: basis_id
        integer :: block = 0
        logical, private :: lent = .false.
        integer(int64) :: sparse_bytes = 0, directory_bytes = 0
        integer(int64) :: reads = 0, payload_bytes = 0, unreported_directory_bytes = 0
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
        character(512) :: message
        integer :: status
        if (self%file%unit/=-1 .or. allocated(self%resident)) call self%close()
        call open_angular_sparse_file(path,self%file,status,message)
        if (status /= 0) call fail_file_io("Error [Input] Open "//path,status,message)
        associate(h=>self%file%header)
            if (h%rank /= rank .or. h%rank_count /= ranks .or. h%orbital_radix /= orbital_index_radix .or. &
                h%block_count > maximum_blocks .or. h%orbital_count > max_orbitals .or. &
                h%csf_count >= huge(0) .or. h%electron_count > huge(0) .or. h%max_multipole_rank > 67 .or. &
                transfer(h%cutoff,0_int64) /= transfer(angular_threshold,0_int64)) &
                call fail_file_io("Error [Input] Open "//path,0,"Incompatible rank, dimensions, radix or cutoff")
            self%basis_id = h%basis_sha256
        end associate
        self%block = 0
        self%sparse_bytes = 0
        self%directory_bytes = 0
        self%reads = 0
        self%payload_bytes = 0
        self%unreported_directory_bytes = 0
    end subroutine

    subroutine preload(self)
        class(angular_dataset), intent(inout) :: self
        integer :: block,i,status
        integer(int64) :: cap
        character(512) :: message

        if (self%file%unit==-1 .or. self%block/=0 .or. self%file%header%rank_count/=1) &
            call fail_file_io("Angular preload",0,"Expected a newly opened serial dataset")
        allocate(self%resident(size(self%file%blocks)),stat=status)
        if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate block table")
        cap = self%file%header%segment_capacity
        do block=1,size(self%resident)
            associate(cache=>self%resident(block),b=>self%file%blocks(block))
                allocate(cache%structure,source=b,stat=status)
                if (status/=0) call fail_file_io("Angular preload",status,"Cannot allocate block structure",block)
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
            ! Swap ownership without copying row arrays or the dictionary on each SCF pass.
            if (self%block/=0) then
                call move_alloc(self%current,self%resident(self%block)%structure)
                call self%resident(self%block)%storage%index%transfer()
                call self%resident(self%block)%storage%rows%transfer()
            end if
            call move_alloc(self%resident(block)%structure,self%current)
            call self%resident(block)%storage%index%transfer()
            call self%resident(block)%storage%rows%transfer()
            self%block = block
            return
        end if
        self%current = self%file%blocks(block)
        call self%streaming%index%release()
        call self%streaming%rows%release()
        call load_window_block(self%file,self%current,block,storage=self%streaming)
        self%unreported_directory_bytes = self%current%block_end-self%current%directory_offset
        self%sparse_bytes = self%sparse_bytes+structure_bytes(self%file%header,self%current)
        self%directory_bytes = self%directory_bytes+self%unreported_directory_bytes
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
        call move_alloc(self%current%row_indices,rows)
        if (allocated(self%resident)) then
            call self%resident(block)%storage%rows%move_to(loan%storage)
        else
            call self%streaming%rows%move_to(loan%storage)
        end if
        self%lent=.true.
        loan%block=block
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
        call move_alloc(rows,self%current%row_indices)
        if (allocated(self%resident)) then
            call loan%storage%move_to(self%resident(block)%storage%rows)
        else
            call loan%storage%move_to(self%streaming%rows)
        end if
        loan%block=0
        self%lent=.false.
    end subroutine

    pure integer(int64) function borrowed_bytes(self) result(bytes)
        class(angular_dataset), intent(in) :: self
        bytes=0
        if (self%lent) bytes=4_int64*self%current%sparse_positions
    end function

    subroutine close_dataset(self)
        class(angular_dataset), intent(inout) :: self
        integer :: status
        character(512) :: message
        if (self%lent) call fail_file_io("Close angular dataset",0,"Row indices still on loan",self%block)
        call close_angular_sparse_file(self%file,status,message)
        if (status /= 0) call fail_file_io("Close angular dataset",status,message)
        if (allocated(self%current)) deallocate(self%current)
        call self%streaming%index%release()
        call self%streaming%rows%release()
        if (allocated(self%resident)) deallocate(self%resident)
        self%resident_bytes = 0
        self%block = 0
    end subroutine
    pure subroutine decode_mcp_label(label, one_electron, orbitals)
        integer, intent(in) :: label
        logical, intent(in) :: one_electron
        integer, intent(out) :: orbitals(4)
        integer :: remaining_label_digits
        if (one_electron) then
            orbitals(1:2) = [mod(label,orbital_index_radix),label/orbital_index_radix]
            orbitals(3:4) = orbitals(1:2)
        else
            remaining_label_digits = label/orbital_index_radix
            orbitals(4) = mod(label,orbital_index_radix)
            orbitals(2) = mod(remaining_label_digits,orbital_index_radix)
            remaining_label_digits = remaining_label_digits/orbital_index_radix
            orbitals(3) = mod(remaining_label_digits,orbital_index_radix)
            orbitals(1) = remaining_label_digits/orbital_index_radix
        end if
    end subroutine decode_mcp_label
end module angular_reader
