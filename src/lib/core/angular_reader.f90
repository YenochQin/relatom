! One validated block directory and one physical segment per active reader.
module angular_reader
    use iso_fortran_env, only: int64, real64
    use angular_sparse_storage
    use angular_window_storage, only: load_window_block, structure_bytes
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix, max_orbitals
    implicit none (type, external)
    private
    public :: angular_dataset, angular_group, angular_threshold, decode_mcp_label
    integer(int64), parameter, public :: column_map_limit = 16777216_int64
    real(real64), parameter :: angular_threshold = 1.0e-10_real64

    type :: angular_group
        integer :: label = 0
        integer(int64) :: offset = 0, count = 0
    end type

    type :: angular_dataset
        type(angular_sparse_file) :: file
        type(angular_sparse_block) :: current
        type(angular_sparse_order_state) :: order
        character(64) :: basis_id
        integer :: block = 0
        integer(int64) :: sparse_bytes = 0, directory_bytes = 0
        integer(int64) :: segment = -1, reads = 0, payload_bytes = 0, unreported_directory_bytes = 0
        integer, allocatable :: positions(:), column_by_position(:)
        logical :: column_map_attempted = .false.
        real(real64), allocatable :: values(:)
    contains
        procedure :: open => open_dataset
        procedure :: select_block
        procedure :: get_group
        procedure :: read_values
        procedure :: prepare_column_map
        procedure :: close => close_dataset
    end type
contains
    subroutine open_dataset(self, path, rank, ranks, maximum_blocks)
        class(angular_dataset), intent(inout) :: self
        character(*), intent(in) :: path
        integer, intent(in) :: rank, ranks, maximum_blocks
        character(512) :: message
        integer :: status
        call open_angular_sparse_file(path,self%file,status,message,allow_windows=.true.)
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
        self%segment = -1
        self%sparse_bytes = 0
        self%directory_bytes = 0
        self%reads = 0
        self%payload_bytes = 0
        self%unreported_directory_bytes = 0
    end subroutine

    subroutine select_block(self, block)
        class(angular_dataset), intent(inout) :: self
        integer, intent(in) :: block
        integer :: status
        character(512) :: message
        if (block < 1 .or. block > size(self%file%blocks)) call fail_file_io("Select angular block",0,"Bad block",block)
        if (self%block == block) return
        if (allocated(self%column_by_position)) deallocate(self%column_by_position)
        self%column_map_attempted = .false.
        self%current = self%file%blocks(block)
        if (window_width(self%file%header) > 0) then
            call load_window_block(self%file,self%current,block)
        else
            associate(b=>self%current)
                call read_angular_sparse_sparse(self%file,int(block,int64),b%column_ends,b%row_indices,status,message)
                if (status /= 0) call fail_file_io("Read angular structure",status,message,block)
                call read_angular_sparse_directory(self%file,int(block,int64),b%channel_offsets,b%group_offsets, &
                    b%labels,status,message)
                if (status /= 0) call fail_file_io("Read angular directory",status,message,block)
            end associate
        end if
        self%unreported_directory_bytes = self%current%block_end-self%current%directory_offset
        self%sparse_bytes = self%sparse_bytes+structure_bytes(self%file%header,self%current)
        self%directory_bytes = self%directory_bytes+self%unreported_directory_bytes
        self%block = block
        call reset_sparse_order_state(self%order)
        self%segment = -1
    end subroutine

    ! The caller owns the group index so matrix and potential scans remain independent.
    logical function get_group(self,channel,index,group) result(found)
        class(angular_dataset), intent(in) :: self
        integer, intent(in) :: channel
        integer(int64), intent(inout) :: index
        type(angular_group), intent(out) :: group
        integer :: slot
        if (window_width(self%file%header)>0) call fail_file_io("Angular group",0,"Window reader required")
        slot = channel-30
        associate(b=>self%current)
            if (slot < 1 .or. slot >= size(b%channel_offsets)) call fail_file_io("Angular group",0,"Invalid channel")
            if (index == 0) index = b%channel_offsets(slot)
            found = index < b%channel_offsets(slot+1)
            if (.not. found) return
            index = index+1
            group%label = b%labels(index)
            group%offset = b%group_offsets(index)
            group%count = b%group_offsets(index+1)-group%offset
        end associate
    end function

    ! Callers with a coordinated budget may fund a larger map. Other readers
    ! keep the historical cap and the same lookup fallback.
    subroutine prepare_column_map(self,limit)
        class(angular_dataset), intent(inout) :: self
        integer(int64), intent(in) :: limit
        integer(int64) :: local
        integer :: status
        if (self%column_map_attempted) return
        self%column_map_attempted = .true.
        associate(b=>self%current,h=>self%file%header)
            if (b%sparse_positions > limit) return
            allocate(self%column_by_position(b%sparse_positions),stat=status)
            if (status /= 0) return
            do local = 1,b%local_columns
                self%column_by_position(b%column_ends(local)+1:b%column_ends(local+1)) = &
                    int(h%rank+1+(local-1)*h%rank_count)
            end do
        end associate
    end subroutine

    subroutine read_values(self,offset,positions,values,columns)
        class(angular_dataset), intent(inout) :: self
        integer(int64), intent(in) :: offset
        integer, intent(out) :: positions(:)
        real(real64), intent(out) :: values(:)
        integer, intent(out), optional :: columns(:)
        integer(int64) :: capacity, segment, local, done, n, start, i
        integer :: status
        character(512) :: message

        if (window_width(self%file%header)>0) call fail_file_io("Angular payload",0,"Window reader required")
        if (offset < 0 .or. offset > self%current%contribution_count-size(values) .or. &
            size(positions) /= size(values)) call fail_file_io("Read angular window",0,"Invalid range",self%block)
        if (present(columns)) then
            if (size(columns) /= size(values)) call fail_file_io("Read angular window",0,"Invalid columns",self%block)
        end if
        capacity = self%file%header%segment_capacity
        done = 0
        do while (done < size(values))
            segment = (offset+done)/capacity
            if (self%segment /= segment) then
                ! A seek starts a new validation interval. Adjacent physical segments
                ! share order state even when read in separate consumer windows.
                if (segment /= self%segment+1) call reset_sparse_order_state(self%order)
                call read_angular_sparse_segment(self%file,int(self%block,int64),segment,self%positions,self%values, &
                    status,message,self%order,self%current)
                if (status /= 0) call fail_file_io("Read angular segment",status,message,self%block)
                self%segment = segment
                self%reads = self%reads+1
                self%payload_bytes = self%payload_bytes+sparse_segment_length(size(self%values,kind=int64))
            end if
            start = mod(offset+done,capacity)
            n = min(size(self%values,kind=int64)-start,size(values,kind=int64)-done)
            positions(done+1:done+n) = self%positions(start+1:start+n)
            values(done+1:done+n) = self%values(start+1:start+n)
            done = done+n
        end do
        if (present(columns)) then
            call self%prepare_column_map(column_map_limit)
            if (allocated(self%column_by_position)) then
                columns = self%column_by_position(positions)
                return
            end if
            do i = 1, size(values)
                local = sparse_position_column(self%current,int(positions(i),int64))
                if (local == 0) call fail_file_io("Recover angular column",0,"Invalid sparse position",self%block)
                columns(i) = int(self%file%header%rank+1+(local-1)*self%file%header%rank_count)
            end do
        end if
    end subroutine

    subroutine close_dataset(self)
        class(angular_dataset), intent(inout) :: self
        integer :: status
        character(512) :: message
        call close_angular_sparse_file(self%file,status,message)
        if (status /= 0) call fail_file_io("Close angular dataset",status,message)
        self%current = angular_sparse_block()
        if (allocated(self%column_by_position)) deallocate(self%column_by_position)
        if (allocated(self%positions)) deallocate(self%positions)
        if (allocated(self%values)) deallocate(self%values)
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
