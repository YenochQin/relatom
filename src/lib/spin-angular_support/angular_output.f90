! One CSF--ANG writer per process. Keep only a block directory and one
! physical segment in memory. Sorted bytes are staged until the directory
! length is known, then copied unchanged behind the directory.
module angular_output
    use iso_fortran_env, only: int64, real64, file_storage_size
    use iso_c_binding, only: c_null_char
    use ieee_arithmetic, only: ieee_is_finite
    use posix_services, only: rename_file
    use angular_sparse_storage
    use angular_reader, only: angular_dataset, angular_group, angular_threshold
    use angular_staging_config, only: segment_capacity, batch_capacity
    use angular_runs, only: sorted_runs, stable_group, check_storage
    use angular_sort_budget, only: growth_room
    use rangular_profile, only: record_stage,stage_clock
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: angular_writer, angular_parent, generation_busy

    type :: angular_parent
        type(angular_dataset) :: dataset
        integer, allocatable :: blocks(:), orbitals(:)
        integer :: block = 0
    end type

    type :: angular_writer
        type(angular_sparse_header) :: header
        type(angular_sparse_block) :: current
        logical :: adaptive = .false.
        integer :: last_position = 0, sort_capacity = batch_capacity
        integer :: unit = -1, scratch = -1, block = 0, pending = 0, channel = 0
        integer(int64) :: next_position, group_count = 0, total_csf = 0
        character(:), allocatable :: path, staging_path
    contains
        procedure :: open => open_output
        procedure :: begin_block
        procedure :: set_columns
        procedure :: add_group
        procedure :: end_channel
        procedure :: end_block
        procedure :: prepare_completion
        procedure :: finish
        procedure :: verify_publication
        procedure :: publish
        procedure, private :: flush_segment
        procedure, private :: check
    end type
contains
    subroutine check(self,status,operation)
        class(angular_writer), intent(in) :: self
        integer, intent(in) :: status
        character(*), intent(in) :: operation
        if (status /= 0) call fail_file_io(operation,status,self%staging_path,self%block)
    end subroutine

    ! Read only the old generation field. A missing or truncated file does
    ! not prevent a fresh full calculation. Never reopen a connected parent.
    logical function generation_busy(path,generation) result(busy)
        character(*), intent(in) :: path
        integer(int64), intent(in) :: generation
        character(32) :: suffix
        character(8) :: previous
        logical :: connected,exists
        integer :: unit,status,close_status

        write(suffix,'(i0)') generation
        inquire(file=path//".part-"//trim(suffix),exist=busy)
        if (busy) return
        inquire(file=path,exist=exists,opened=connected,number=unit)
        if (.not. exists) return
        if (.not. connected) then
            open(newunit=unit,file=path,status="old",form="unformatted",access="stream",action="read",iostat=status)
            if (status /= 0) return
        end if
        read(unit,pos=49,iostat=status) previous
        if (status == 0) busy = previous == put_i64(generation)
        if (.not. connected) then
            close(unit,iostat=close_status)
            if (close_status /= 0) call fail_file_io("Close angular generation probe",close_status,path)
        end if
    end function

    subroutine open_output(self,path,rank,ranks,generation,core,kmax,electrons,orbitals,sizes,flags,basis)
        class(angular_writer), intent(out) :: self
        character(*), intent(in) :: path,basis
        integer, intent(in) :: rank,ranks,core,kmax,electrons,orbitals,sizes(:),flags
        integer(int64), intent(in) :: generation
        character(32) :: suffix
        character(512) :: message
        integer :: i,status
        logical :: layout
        write(suffix,'(i0)') generation
        self%path = path
        self%staging_path = path//".part-"//trim(suffix)
        if (file_storage_size /= 8 .or. storage_size(0) /= 32) call self%check(1,"Unsupported angular byte layout")
        if (kmax > 67) call self%check(1,"Unsupported multipole rank")
        associate(h=>self%header)
            h%order_kind = 1
            h%rank = rank
            h%rank_count = ranks
            h%generation = generation
            h%segment_capacity = segment_capacity
            h%orbital_radix = orbital_index_radix
            h%max_multipole_rank = kmax
            h%core_subshell_count = core
            h%electron_count = electrons
            h%orbital_count = orbitals
            h%csf_count = sum(int(sizes,int64))
            h%block_count = size(sizes)
            h%interaction_flags = flags
            h%cutoff = angular_threshold
            if (len_trim(basis) /= 64) call self%check(1,"Invalid basis identifier")
            do i = 1, 32
                read(basis(2*i-1:2*i),'(z2)',iostat=status) h%basis_sha256(i)
                call self%check(status,"Decode basis identifier")
            end do
            call validate_header_metadata(h,.false.,layout,message)
            if (len_trim(message) /= 0) call self%check(1,message)
            self%next_position = 1+sparse_header_bytes+h%block_count*sparse_block_entry_bytes
        end associate
        open(newunit=self%unit,file=self%staging_path,form="unformatted",access="stream", &
            status="new",action="write",iostat=status)
        call self%check(status,"Create angular output")
    end subroutine

    subroutine begin_block(self,block,csfs,symmetry,cutoff)
        class(angular_writer), intent(inout) :: self
        integer, intent(in) :: block,csfs,symmetry,cutoff
        integer :: status
        if (cutoff < 0 .or. cutoff > csfs) call self%check(1,"Invalid angular block cutoff")
        if (self%block+1 /= block .or. block > self%header%block_count) call self%check(1,"Bad block sequence")
        self%block = block
        self%channel = 31
        self%total_csf = self%total_csf+csfs
        self%current = angular_sparse_block()
        associate(b=>self%current)
            b%two_j = abs(symmetry)-1
            b%parity = sign(1,symmetry)
            b%csf_count = csfs
            b%cutoff = cutoff
            b%sparse_offset = self%next_position-1
            allocate(b%channel_offsets(self%header%max_multipole_rank+3),b%labels(256),b%group_offsets(257), &
                b%positions(segment_capacity),b%coefficients(segment_capacity),stat=status)
            call self%check(status,"Allocate angular directory")
            b%channel_offsets = 0
            b%group_offsets(1) = 0
        end associate
        open(newunit=self%scratch,file=self%staging_path//".segments",form="unformatted", &
            access="stream",status="new",action="readwrite",iostat=status)
        call self%check(status,"Create angular segment spool")
    end subroutine

    subroutine set_columns(self,ends,rows)
        class(angular_writer), intent(inout) :: self
        integer, allocatable, intent(inout) :: ends(:)
        integer, intent(in) :: rows
        integer :: status,i
        character(4), allocatable :: encoded(:)
        associate(b=>self%current)
            b%local_columns = size(ends)
            b%sparse_positions = rows
            allocate(b%column_ends(size(ends)+1),encoded(size(ends)+1),stat=status)
            call self%check(status,"Allocate angular column ends")
            b%column_ends(1) = 0
            b%column_ends(2:) = ends
            deallocate(ends)
            do i = 1, size(encoded)
                encoded(i) = put_i32(b%column_ends(i))
            end do
            write(self%unit,pos=b%sparse_offset+1,iostat=status) encoded
            call self%check(status,"Write angular column ends")
            b%directory_offset = b%sparse_offset+4*(b%local_columns+1+b%sparse_positions)
            if (mod(b%directory_offset,8_int64) /= 0) then
                write(self%unit,pos=b%directory_offset+1,iostat=status) put_i32(0)
                call self%check(status,"Pad sparse structure")
                b%directory_offset = b%directory_offset+4
            end if
        end associate
    end subroutine

    subroutine flush_segment(self)
        class(angular_writer), intent(inout) :: self
        character(:), allocatable :: payload
        integer :: status
        logical :: ok
        if (self%pending == 0) return
        call build_segment_payload(self%current,1_int64,int(self%pending,int64),payload,ok)
        if (.not. ok) call self%check(1,"Encode angular segment")
        write(self%scratch,iostat=status) payload
        call self%check(status,"Stage angular segment")
        self%pending = 0
    end subroutine

    subroutine add_group(self,label,columns,positions,values,parent,retained)
        class(angular_writer), intent(inout) :: self
        integer, intent(in) :: label,columns(:),positions(:)
        real(real64), intent(in) :: values(:)
        type(angular_dataset), optional, intent(inout) :: parent
        type(angular_group), optional, intent(in) :: retained
        integer, allocatable :: labels(:)
        integer(int64), allocatable :: offsets(:)
        integer(int64) :: remaining,first,room
        integer :: capacity,status,i,local,n,start
        logical :: continuation
        associate(b=>self%current,h=>self%header)
            if (size(columns) /= size(values) .or. size(positions) /= size(values)) &
                call self%check(1,"Angular group dimensions differ")
            continuation = .false.
            if (b%group_count > b%channel_offsets(self%channel-30)) then
                if (label < b%labels(b%group_count)) call self%check(1,"Decreasing angular group label")
                continuation = label == b%labels(b%group_count)
            end if
            if (continuation .and. present(retained)) &
                call self%check(1,"Unexpected repeated group")
            if (.not. continuation) self%last_position = 0
            if (present(retained)) then
                if (.not. present(parent)) call self%check(1,"Missing parent dataset")
                if (parent%file%header%order_kind == 0) then
                    call convert_parent_group(self,parent,retained)
                else
                    first = retained%offset
                    remaining = retained%count
                    do while (remaining > 0)
                        n = int(min(remaining,int(segment_capacity-self%pending,int64)))
                        start = self%pending+1
                        call parent%read_values(first,b%positions(start:start+n-1),b%coefficients(start:start+n-1))
                        self%last_position = b%positions(start+n-1)
                        self%pending = self%pending+n
                        if (self%pending == segment_capacity) call self%flush_segment()
                        first = first+n
                        remaining = remaining-n
                    end do
                end if
                if (size(positions) > 0) then
                    if (positions(1) <= parent%current%sparse_positions) call self%check(1,"Overlapping LBL positions")
                end if
                b%contribution_count = b%contribution_count+retained%count
            end if
            do i = 1, size(values)
                if (positions(i) < self%last_position) &
                    call self%check(1,"Decreasing canonical angular position")
                self%last_position = positions(i)
                if (columns(i) <= h%rank .or. columns(i) > b%csf_count .or. &
                    mod(columns(i)-1,h%rank_count) /= h%rank) call self%check(1,"Invalid angular column")
                local = (columns(i)-1)/h%rank_count+1
                if (positions(i) <= b%column_ends(local) .or. positions(i) > b%column_ends(local+1) .or. &
                    (self%channel == 31 .and. positions(i) == b%column_ends(local+1)) .or. &
                    .not. ieee_is_finite(values(i))) call self%check(1,"Invalid angular contribution")
                self%pending = self%pending+1
                b%positions(self%pending) = positions(i)
                b%coefficients(self%pending) = values(i)
                if (self%pending == segment_capacity) call self%flush_segment()
            end do
            b%contribution_count = b%contribution_count+size(values,kind=int64)
            if (continuation) then
                b%group_offsets(b%group_count+1) = b%contribution_count
                return
            end if
            capacity = size(b%labels)
            if (b%group_count == capacity) then
                if (capacity >= shiftr(huge(0),1)) call self%check(1,"Angular directory overflow")
                ! Both directory generations coexist until move_alloc.
                call record_stage("sort_directory_peak_bytes",self%block,stage_clock(),36_int64*capacity+16,storage="directory")
                if (self%adaptive) then
                    room = growth_room()
                    if (room >= 0 .and. room < 24_int64*capacity+8) call self%check(1,"Angular directory memory shortfall")
                end if
                allocate(labels(2*capacity),offsets(2*capacity+1),stat=status)
                call self%check(status,"Grow angular directory")
                labels(:capacity) = b%labels
                offsets(:capacity+1) = b%group_offsets
                call move_alloc(labels,b%labels)
                call move_alloc(offsets,b%group_offsets)
            end if
            b%group_count = b%group_count+1
            b%labels(b%group_count) = label
            b%group_offsets(b%group_count+1) = b%contribution_count
        end associate
    end subroutine

    ! A heap parent has no emission ordinals. For each mapped label, stable
    ! position order is sufficient only if every position occurs exactly once.
    subroutine convert_parent_group(self,parent,group)
        class(angular_writer), intent(inout) :: self
        type(angular_dataset), intent(inout) :: parent
        type(angular_group), intent(in) :: group
        type(sorted_runs) :: runs
        integer, allocatable :: columns(:),positions(:),keys(:)
        real(real64), allocatable :: values(:)
        integer :: capacity,status,n
        integer(int64) :: consumed,room

        capacity = int(min(group%count,int(self%sort_capacity,int64)))
        if (self%adaptive .and. capacity > batch_capacity) then
            room = growth_room()
            if (room < 0) then
                capacity = batch_capacity
            else
                capacity = int(min(int(capacity,int64),room/80))
            end if
            if (capacity < 1) call self%check(1,"Insufficient parent merge workspace")
        end if
        do
            allocate(columns(capacity),positions(capacity),keys(capacity),values(capacity),stat=status)
            if (status == 0 .or. capacity == 1) exit
            if (allocated(columns)) deallocate(columns)
            if (allocated(positions)) deallocate(positions)
            if (allocated(keys)) deallocate(keys)
            if (allocated(values)) deallocate(values)
            capacity = capacity/2
        end do
        call self%check(status,"Allocate LBL conversion batch")
        if (group%count > capacity) &
            call runs%start(self%staging_path//".parent",self%block,self%channel,capacity)
        consumed = 0
        do while (consumed < group%count)
            n = int(min(group%count-consumed,int(capacity,int64)))
            call parent%read_values(group%offset+consumed,positions(:n),values(:n))
            ! The validated parent structure is copied as a prefix. No column lookup is needed.
            columns(:n) = 0
            keys(:n) = positions(:n)
            if (group%count > capacity) then
                call runs%append(columns(:n),positions(:n),keys(:n),values(:n))
            else
                call stable_group(columns,positions,keys,values)
                call emit_unique(n)
            end if
            consumed = consumed+n
        end do
        if (group%count <= capacity) return
        call runs%finish(group%count)
        do while (runs%offset < group%count)
            call runs%next(columns,positions,keys,values,n)
            call emit_unique(n)
        end do
    contains
        subroutine emit_unique(length)
            integer, intent(in) :: length
            integer :: i
            do i = 1,length
                if (positions(i) == self%last_position) &
                    call self%check(1,"Duplicate heap parent key. Rebuild parent with n")
                if (positions(i) < self%last_position .or. positions(i) /= keys(i) .or. &
                    positions(i) > parent%current%sparse_positions) call self%check(1,"Invalid LBL position order")
                self%last_position = positions(i)
                self%pending = self%pending+1
                self%current%positions(self%pending) = positions(i)
                self%current%coefficients(self%pending) = values(i)
                if (self%pending == segment_capacity) call self%flush_segment()
            end do
        end subroutine
    end subroutine

    subroutine end_channel(self,channel)
        class(angular_writer), intent(inout) :: self
        integer, intent(in) :: channel
        if (channel /= self%channel) call self%check(1,"Incomplete angular channel")
        self%current%channel_offsets(channel-29) = self%current%group_count
        self%channel = channel+1
    end subroutine

    subroutine end_block(self)
        class(angular_writer), intent(inout) :: self
        character(:), allocatable :: bytes
        character(512) :: message
        integer :: status,n
        integer(int64) :: length,offset,expected_length
        logical :: ok
        call self%flush_segment()
        if (self%channel /= self%header%max_multipole_rank+33) call self%check(1,"Missing angular channels")
        associate(b=>self%current)
            b%labels = b%labels(:b%group_count)
            b%group_offsets = b%group_offsets(:b%group_count+1)
            call validate_block_metadata(self%header,b,message)
            if (len_trim(message) /= 0) call self%check(1,message)
            call validate_directory_arrays(self%header,b,.false.,message)
            if (len_trim(message) /= 0) call self%check(1,message)
            call build_directory_bytes(self%header,b,bytes,ok)
            if (.not. ok) call self%check(1,"Encode angular directory")
            write(self%unit,pos=b%directory_offset+1,iostat=status) bytes
            call self%check(status,"Write angular directory")
            b%data_offset = b%directory_offset+len(bytes,kind=int64)
            inquire(unit=self%scratch,size=length,iostat=status)
            call self%check(status,"Measure angular payload")
            expected_length = sparse_segment_length(int(segment_capacity,int64)) * (b%contribution_count/segment_capacity)
            if (mod(b%contribution_count,int(segment_capacity,int64)) /= 0) then
                expected_length = expected_length + sparse_segment_length(mod(b%contribution_count,int(segment_capacity,int64)))
            end if
            if (length /= expected_length) call self%check(1,"Angular segment length mismatch")
            call check_storage(self%staging_path,length+sparse_footer_bytes,0,self%block)
            deallocate(bytes)
            allocate(character(1048576) :: bytes)
            offset = 0
            do while (offset < length)
                n = int(min(length-offset,len(bytes,kind=int64)))
                read(self%scratch,pos=offset+1,iostat=status) bytes(:n)
                call self%check(status,"Read staged angular segment")
                write(self%unit,iostat=status) bytes(:n)
                call self%check(status,"Write angular segment")
                offset = offset+n
            end do
            close(self%scratch,status="delete",iostat=status)
            call self%check(status,"Close segment spool")
            b%block_end = b%data_offset+length
            self%next_position = b%block_end+1
            self%group_count = self%group_count+b%group_count
            call build_block_entry_bytes(b,b%sparse_offset,b%directory_offset,b%data_offset,b%block_end,bytes)
            write(self%unit,pos=1+sparse_header_bytes+(self%block-1)*sparse_block_entry_bytes,iostat=status) bytes
            call self%check(status,"Write angular block table")
        end associate
        self%current = angular_sparse_block()
    end subroutine

    subroutine prepare_completion(self)
        class(angular_writer), intent(inout) :: self
        character(:), allocatable :: bytes
        integer :: status
        integer(int64) :: length
        if (self%block /= self%header%block_count .or. self%total_csf /= self%header%csf_count) &
            call self%check(1,"Incomplete angular output")
        self%header%footer_start = self%next_position-1
        call build_header_bytes(self%header,bytes)
        write(self%unit,pos=1,iostat=status) bytes
        call self%check(status,"Write angular header")
        flush(self%unit,iostat=status)
        call self%check(status,"Flush angular payload before completion")
        inquire(unit=self%unit,size=length,iostat=status)
        call self%check(status,"Measure angular payload before completion")
        if (length /= self%header%footer_start) call self%check(1,"Incomplete angular payload")
    end subroutine

    subroutine finish(self)
        class(angular_writer), intent(inout) :: self
        integer :: status
        integer(int64) :: length
        if (self%header%footer_start /= self%next_position-1 .or. &
            self%header%footer_start > huge(length)-sparse_footer_bytes) call self%check(1,"Invalid angular footer offset")
        length = self%header%footer_start+sparse_footer_bytes
        write(self%unit,pos=self%next_position,iostat=status) put_i64(length), &
            put_i64(self%header%generation),sparse_footer_magic
        call self%check(status,"Write angular completion")
        close(self%unit,iostat=status)
        call self%check(status,"Close angular output")
        inquire(file=self%staging_path,size=length,iostat=status)
        call self%check(status,"Check angular output size")
        if (length /= self%header%footer_start+sparse_footer_bytes) call self%check(1,"Wrong angular file size")
    end subroutine

    subroutine publish(self)
        class(angular_writer), intent(in) :: self
        call self%check(rename_file(self%staging_path//c_null_char,self%path//c_null_char),"Publish angular output")
    end subroutine

    ! The normal reader has already checked the block table, length and
    ! repeated generation in the footer. Bind it to this writer as well.
    subroutine verify_publication(self,dataset)
        class(angular_writer), intent(in) :: self
        type(angular_dataset), intent(inout) :: dataset
        character(:), allocatable :: expected,actual
        call build_header_bytes(self%header,expected)
        call build_header_bytes(dataset%file%header,actual)
        if (actual /= expected .or. sum(dataset%file%blocks%group_count) /= self%group_count) &
            call fail_file_io("Published angular metadata differs from writer",0,self%path)
        call dataset%close()
    end subroutine
end module angular_output
