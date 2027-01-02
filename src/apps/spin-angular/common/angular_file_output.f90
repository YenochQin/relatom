! One ANG-CSFS writer per process. Finish the block dictionary after all windows.
module angular_file_output
    use ci_cache_io, only: order_begin, order_finish, observe_angular
    use iso_fortran_env, only: int64, real64, file_storage_size
    use binary_stream_writer, only: stream_writer, require_stream
    use angular_sparse_storage
    use angular_window_core, only: selected_order
    use angular_reader, only: angular_dataset, angular_threshold
    use angular_staging_config, only: segment_capacity
    use input_error_handling, only: fail_file_io
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: file_writer, angular_parent, generation_busy, set_channels, allocate_channels

    type :: angular_parent
        type(angular_dataset) :: dataset
        integer, allocatable :: blocks(:), orbitals(:)
        integer :: block = 0
    contains
        procedure :: map_label
    end type

    type :: file_writer
        type(angular_sparse_header) :: header
        type(angular_sparse_block) :: current
        type(stream_writer) :: stream
        integer :: block = 0
        integer(int64) :: next_position, group_count = 0, total_csf = 0
        character(:), allocatable :: path, staging_path
    contains
        procedure :: open => open_output
        procedure :: open_stream
        procedure :: initialize_channels
        procedure :: begin_block
        procedure :: close_block
        procedure :: prepare_completion
        procedure :: finish
        procedure :: verify_publication
        procedure :: publish
        procedure, private :: check
    end type
contains
    ! The descriptor reader verifies that this injection is strictly increasing.
    ! Replacing each radix digit therefore preserves canonical order and equality.
    integer function map_label(self,channel,label) result(mapped_label)
        class(angular_parent), intent(in) :: self
        integer, intent(in) :: channel,label
        integer :: digit,orbital
        integer(int64) :: packed,mapped,factor
        packed=label
        factor=1
        mapped=0
        do digit=1,merge(2,4,channel==31)
            orbital=int(mod(packed,int(orbital_index_radix,int64)))
            if (orbital<1 .or. orbital>size(self%orbitals)) &
                call fail_file_io("Map parent label",0,"Invalid parent orbital",self%block)
            mapped=mapped+factor*self%orbitals(orbital)
            packed=packed/orbital_index_radix
            factor=factor*orbital_index_radix
        end do
        if (packed/=0 .or. mapped<1 .or. mapped>huge(0)) &
            call fail_file_io("Map parent label",0,"Invalid orbital mapping",self%block)
        mapped_label=int(mapped)
    end function

    subroutine check(self,status,operation)
        class(file_writer), intent(inout) :: self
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
        class(file_writer), intent(out) :: self
        character(*), intent(in) :: path,basis
        integer, intent(in) :: rank,ranks,core,kmax,electrons,orbitals,sizes(:),flags
        integer(int64), intent(in) :: generation
        character(512) :: message
        character(:),allocatable :: provisional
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
            call validate_header_metadata(h,message)
            if (len_trim(message) /= 0) call self%check(1,message)
            self%next_position = 1+sparse_header_bytes+h%block_count*sparse_block_entry_bytes
        end associate
        call build_header_bytes(self%header,provisional)
        call order_begin(path,provisional,ranks)
        call self%open_stream()
        call self%stream%observe(observe_angular)
        self%staging_path = self%stream%staging_path()
    end subroutine

    subroutine open_stream(self)
        class(file_writer), intent(inout) :: self
        call self%stream%open_staged(self%path,fixed_suffix=".part")
        call require_stream(self%stream)
    end subroutine

    subroutine initialize_channels(self)
        class(file_writer), intent(inout) :: self
        integer :: status
        call allocate_channels(self,status)
        call set_channels(self,status)
    end subroutine

    subroutine allocate_channels(self,status)
        class(file_writer), intent(inout) :: self
        integer, intent(out) :: status
        allocate(self%current%channel_offsets(self%header%max_multipole_rank+3),stat=status)
    end subroutine

    subroutine set_channels(self,status)
        class(file_writer), intent(inout) :: self
        integer, intent(in) :: status
        call self%check(status,"Allocate window channels")
        self%current%channel_offsets=0
    end subroutine

    subroutine begin_block(self,block,csfs,symmetry,cutoff)
        class(file_writer), intent(inout) :: self
        integer, intent(in) :: block,csfs,symmetry,cutoff
        if (cutoff < 0 .or. cutoff > csfs) call self%check(1,"Invalid angular block cutoff")
        if (self%block+1 /= block .or. block > self%header%block_count) call self%check(1,"Bad block sequence")
        self%block = block
        self%total_csf = self%total_csf+csfs
        self%current = angular_sparse_block()
        associate(b=>self%current)
            b%two_j = abs(symmetry)-1
            b%parity = sign(1,symmetry)
            b%csf_count = csfs
            b%cutoff = cutoff
            b%sparse_offset = self%next_position-1
        end associate
        call self%initialize_channels()
    end subroutine

    subroutine close_block(self)
        class(file_writer), intent(inout) :: self
        character(:), allocatable :: bytes
        character(512) :: message
        associate(b=>self%current)
            call validate_block_metadata(self%header,b,message)
            if (message/="") call self%check(1,message)
            self%next_position = b%block_end+1
            self%group_count = self%group_count+b%group_count
            call build_block_entry_bytes(b,b%sparse_offset,b%directory_offset,b%data_offset,b%block_end,bytes)
            call self%stream%write_at(sparse_header_bytes+(self%block-1_int64)*sparse_block_entry_bytes,bytes)
            call require_stream(self%stream)
        end associate
        self%current = angular_sparse_block()
    end subroutine

    subroutine prepare_completion(self)
        class(file_writer), intent(inout) :: self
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
        class(file_writer), intent(inout) :: self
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
        class(file_writer), intent(inout) :: self
        call self%stream%publish()
        call require_stream(self%stream)
        call order_finish()
    end subroutine

    ! The normal reader has already checked the block table, length and
    ! repeated generation in the footer. Bind it to this writer as well.
    subroutine verify_publication(self,dataset)
        class(file_writer), intent(in) :: self
        type(angular_dataset), intent(inout) :: dataset
        character(:), allocatable :: expected,actual
        call build_header_bytes(self%header,expected)
        call build_header_bytes(dataset%file%header,actual)
        if (actual /= expected .or. sum(dataset%file%blocks%group_count) /= self%group_count) &
            call fail_file_io("Published angular metadata differs from writer",0,self%path)
        call dataset%close()
    end subroutine
end module angular_file_output
