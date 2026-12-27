! One ANG-CSFS writer per process. Write each segment exactly once; the
! trailing group directory is known only after the final contribution.
module angular_output
    use iso_fortran_env, only: int64, real64, file_storage_size
    use binary_stream_writer, only: stream_writer, require_stream
    use ieee_arithmetic, only: ieee_is_finite
    use angular_sparse_storage
    use angular_window_writer, only: selected_order
    use angular_reader, only: angular_dataset, angular_group, angular_threshold
    use angular_staging_config, only: segment_capacity, batch_capacity
    use angular_runs, only: check_storage
    use angular_sort_budget, only: growth_room
    use rangular_profile, only: record_stage,stage_clock,record_stage_seconds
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
        integer :: last_position = 0, sort_capacity = batch_capacity, shared_ranks = 1
        type(stream_writer) :: stream
        integer :: block = 0, pending = 0, channel = 0
        integer(int64) :: next_position, group_count = 0, total_csf = 0
        character(:), allocatable :: path, staging_path
    contains
        procedure :: open => open_output
        procedure :: begin_block
        procedure :: set_columns
        procedure :: add_group
        procedure :: end_channel
        procedure :: end_block
        procedure :: close_block
        procedure :: prepare_completion
        procedure :: finish
        procedure :: verify_publication
        procedure :: publish
        procedure, private :: flush_segment
        procedure, private :: check
    end type
contains
    subroutine check(self,status,operation)
        class(angular_writer), intent(inout) :: self
        integer, intent(in) :: status
        character(*), intent(in) :: operation
        if (status == 0) return
        call self%stream%abort()
        call fail_file_io(operation,status,self%path,self%block)
    end subroutine

    ! Read only the old generation field. A missing or truncated file does
    ! not prevent a fresh full calculation. Never reopen a connected parent.
    logical function generation_busy(path,generation) result(busy)
        character(*), intent(in) :: path
        integer(int64), intent(in) :: generation
        character(8) :: previous
        logical :: connected,exists
        integer :: unit,status,close_status

        busy = .false.
        inquire(file=path,exist=exists,opened=connected,number=unit)
        if (.not. exists) return
        if (.not. connected) then
            open(newunit=unit,file=path,status="old",form="unformatted",access="stream",action="read",iostat=status)
            if (status /= 0) return
        end if
        read(unit,pos=105,iostat=status) previous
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
        character(512) :: message
        logical :: layout
        self%path = path
        if (file_storage_size /= 8 .or. storage_size(0) /= 32) call self%check(1,"Unsupported angular byte layout")
        if (kmax > 67) call self%check(1,"Unsupported multipole rank")
        associate(h=>self%header)
            h%order_kind = selected_order()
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
            h%basis_sha256 = basis
            call validate_header_metadata(h,.false.,layout,message,allow_windows=.true.)
            if (len_trim(message) /= 0) call self%check(1,message)
            self%next_position = 1+sparse_header_bytes+h%block_count*sparse_block_entry_bytes
        end associate
        call self%stream%open_staged(path,fixed_suffix=".part")
        call require_stream(self%stream)
        self%staging_path = self%stream%staging_path()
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
            if (window_width(self%header)>0) then
                allocate(b%channel_offsets(self%header%max_multipole_rank+3),stat=status)
                call self%check(status,"Allocate window channels")
                b%channel_offsets=0
                return
            end if
            allocate(b%channel_offsets(self%header%max_multipole_rank+3),b%labels(256),b%group_offsets(257), &
                b%positions(segment_capacity),b%coefficients(segment_capacity),stat=status)
            call self%check(status,"Allocate angular directory")
            b%channel_offsets = 0
            b%group_offsets(1) = 0
        end associate
    end subroutine

    subroutine set_columns(self,ends,rows)
        class(angular_writer), intent(inout) :: self
        integer, allocatable, intent(inout) :: ends(:)
        integer, intent(in) :: rows
        integer :: status
        associate(b=>self%current)
            b%local_columns = size(ends)
            b%sparse_positions = rows
            allocate(b%column_ends(size(ends)+1),stat=status)
            call self%check(status,"Allocate angular column ends")
            b%column_ends(1) = 0
            b%column_ends(2:) = ends
            deallocate(ends)
            call self%stream%seek(b%sparse_offset)
            call self%stream%append(b%column_ends)
            call self%stream%seek(b%sparse_offset+4*(b%local_columns+1+b%sparse_positions))
            call self%stream%pad_align8()
            call require_stream(self%stream)
            b%data_offset = self%stream%tell()
        end associate
    end subroutine

    subroutine flush_segment(self)
        class(angular_writer), intent(inout) :: self
        if (self%pending == 0) return
        associate(b=>self%current)
            call append_segment(self%stream,b%positions(:self%pending),b%coefficients(:self%pending))
        end associate
        call require_stream(self%stream)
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
                    room = growth_room(shared_ranks=self%shared_ranks)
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

    subroutine end_channel(self,channel)
        class(angular_writer), intent(inout) :: self
        integer, intent(in) :: channel
        if (channel /= self%channel) call self%check(1,"Incomplete angular channel")
        self%current%channel_offsets(channel-29) = self%current%group_count
        self%channel = channel+1
    end subroutine

    subroutine end_block(self)
        class(angular_writer), intent(inout) :: self
        character(512) :: message
        integer(int64) :: expected_length
        call self%flush_segment()
        if (self%channel /= self%header%max_multipole_rank+33) call self%check(1,"Missing angular channels")
        associate(b=>self%current)
            b%labels = b%labels(:b%group_count)
            b%group_offsets = b%group_offsets(:b%group_count+1)
            call validate_block_metadata(self%header,b,message)
            if (len_trim(message) /= 0) call self%check(1,message)
            call validate_directory_arrays(self%header,b,.false.,message)
            if (len_trim(message) /= 0) call self%check(1,message)
            b%directory_offset = self%stream%tell()
            expected_length = sparse_segment_length(int(segment_capacity,int64)) * (b%contribution_count/segment_capacity)
            if (mod(b%contribution_count,int(segment_capacity,int64)) /= 0) then
                expected_length = expected_length + sparse_segment_length(mod(b%contribution_count,int(segment_capacity,int64)))
            end if
            if (b%directory_offset-b%data_offset /= expected_length) call self%check(1,"Angular segment length mismatch")
            call check_storage(self%staging_path,12*b%group_count+8*(size(b%channel_offsets)+2)+sparse_footer_bytes, &
                0,self%block)
            call append_directory(self%stream,b)
            b%block_end = self%stream%tell()
            call record_stage_seconds("sort_formal_sparse_bytes",self%block,0.0_real64,b%data_offset-b%sparse_offset, &
                storage="ANG-CSFS")
            call record_stage_seconds("sort_formal_payload_bytes",self%block,0.0_real64,expected_length,storage="ANG-CSFS")
            call record_stage_seconds("sort_formal_directory_bytes",self%block,0.0_real64,b%block_end-b%directory_offset, &
                storage="ANG-CSFS")
        end associate
        call self%close_block()
    end subroutine

    subroutine close_block(self)
        class(angular_writer), intent(inout) :: self
        character(:), allocatable :: bytes
        character(512) :: message
        associate(b=>self%current)
            if (window_width(self%header)>0) then
                call validate_block_metadata(self%header,b,message)
                if (message/="") call self%check(1,message)
            end if
            self%next_position = b%block_end+1
            self%group_count = self%group_count+b%group_count
            call build_block_entry_bytes(b,b%sparse_offset,b%directory_offset,b%data_offset,b%block_end,bytes)
            call self%stream%write_at(sparse_header_bytes+(self%block-1_int64)*sparse_block_entry_bytes,bytes)
            call require_stream(self%stream)
        end associate
        self%current = angular_sparse_block()
    end subroutine

    subroutine prepare_completion(self)
        class(angular_writer), intent(inout) :: self
        character(:), allocatable :: bytes
        if (self%block /= self%header%block_count .or. self%total_csf /= self%header%csf_count) &
            call self%check(1,"Incomplete angular output")
        self%header%footer_start = self%next_position-1
        call build_header_bytes(self%header,bytes)
        call self%stream%write_at(0_int64,bytes)
        call self%stream%check_size(self%header%footer_start)
        call require_stream(self%stream)
    end subroutine

    ! MPI callers agree between preparation, sealing and publication.
    subroutine finish(self)
        class(angular_writer), intent(inout) :: self
        integer(int64) :: length
        if (self%header%footer_start /= self%next_position-1 .or. &
            self%header%footer_start > huge(length)-sparse_footer_bytes) call self%check(1,"Invalid angular footer offset")
        length = self%header%footer_start+sparse_footer_bytes
        call self%stream%append([length,self%header%generation])
        call self%stream%append(sparse_footer_magic)
        call self%stream%seal()
        call require_stream(self%stream)
    end subroutine

    subroutine publish(self)
        class(angular_writer), intent(inout) :: self
        call self%stream%publish()
        call require_stream(self%stream)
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
        call record_stage_seconds("sort_formal_file_bytes",0,0.0_real64,self%header%footer_start+sparse_footer_bytes, &
            storage="verified")
    end subroutine
end module angular_output
