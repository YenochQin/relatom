module angular_window_writer
    use iso_fortran_env, only: int64
    use angular_sparse_storage, only: angular_sparse_header,angular_sparse_block
    use binary_stream_writer, only: stream_writer,require_stream
    use angular_columns, only: sparse_columns
    use angular_output, only: angular_writer
    use angular_window_core
    use iso_fortran_env, only: real64
    use binary_stream_writer, only: stream_write_metrics
    use memory_ledger, only: memory_object
    use rangular_profile, only: record_stage_seconds,stage_clock,stage_seconds,profile_enabled
    implicit none (type, external)
    private
    public :: window_builder, selected_order

    type, extends(window_state) :: window_builder
        type(memory_object) :: inputs,dictionary
        type(memory_object) :: sorting,directory,positions
        integer(int64) :: peak=0,payload=0,directories=0
        integer :: rank = 0
    contains
        procedure :: flush
        procedure :: finish
        procedure :: start => start_observed
        procedure :: reserve
        procedure :: replace_input
        procedure :: replace_keys
        procedure :: release_sort
        procedure :: release_directory
        procedure :: release_packed
        procedure :: allocate_sort
        procedure :: allocate_directory
        procedure :: allocate_packed
    end type
contains
    subroutine start_observed(self,h,b,block,grant,structure,out)
        class(window_builder), intent(out) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        integer, intent(in) :: block
        integer(int64), intent(in) :: grant
        type(sparse_columns), intent(out) :: structure
        type(stream_writer), intent(inout) :: out
        call start(self,h,b,block,grant,structure,out)
        self%rank=h%rank
    end subroutine

    subroutine reserve(self,extra)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: extra
        integer(int64) :: bytes
        bytes=live_bytes(self)+extra
        self%peak=max(self%peak,bytes)
        call check_reservation(self,bytes)
    end subroutine

    subroutine replace_input(self,n)
        class(window_builder), intent(inout) :: self
        integer, intent(in) :: n
        type(memory_object) :: replacement
        type(records) :: grown
        integer :: status
        call self%inputs%touch(20_int64*self%used)
        call replacement%request('window_input',self%rank,self%block,20_int64*n,replacing=self%inputs)
        call allocate_records(grown,int(n,int64),status)
        call replacement%acquire(status,promised=20_int64*self%used)
        call fill_input(self,grown,status)
        call replacement%touch(20_int64*self%used)
        call install_input(self,grown)
        call replacement%move_to(self%inputs)
    end subroutine

    subroutine replace_keys(self,capacity)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        type(memory_object) :: replacement
        integer(int64), allocatable :: keys(:)
        integer, allocatable :: slots(:)
        integer :: status
        call replacement%request('dictionary',self%rank,self%block,12*capacity,replacing=self%dictionary)
        call allocate_keys(capacity,keys,slots,status)
        call replacement%acquire(status,promised=12_int64*self%unique)
        call fill_keys(self,keys,slots,status)
        call replacement%touch(12_int64*self%unique)
        call install_keys(self,keys,slots)
        call replacement%move_to(self%dictionary)
    end subroutine

    subroutine release_sort(self)
        class(window_builder), intent(inout) :: self
        call self%window_state%release_sort()
        call self%sorting%release()
    end subroutine

    subroutine allocate_sort(self,capacity,status)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: capacity
        integer, intent(out) :: status
        call self%sorting%request('window_sort',self%rank,self%block,20*capacity)
        call self%window_state%allocate_sort(capacity,status)
        call self%sorting%acquire(status,promised=20_int64*self%used)
    end subroutine

    subroutine release_directory(self)
        class(window_builder), intent(inout) :: self
        call self%window_state%release_directory()
        call self%directory%release()
    end subroutine

    subroutine allocate_directory(self,groups)
        class(window_builder), intent(inout) :: self
        integer, intent(in) :: groups
        integer(int64) :: capacity
        integer :: status
        capacity = directory_capacity(self,groups)
        if (capacity<0) return
        call self%directory%request('window_directory',self%rank,self%block,4*capacity)
        call create_directory(self,capacity,status)
        call self%directory%acquire(status,promised=8_int64*groups)
        call check_directory(self,status)
    end subroutine

    subroutine release_packed(self)
        class(window_builder), intent(inout) :: self
        call self%window_state%release_packed()
        call self%positions%release()
    end subroutine

    subroutine allocate_packed(self,bytes,status)
        class(window_builder), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        integer, intent(out) :: status
        call self%positions%request('window_pack',self%rank,self%block,bytes)
        call self%window_state%allocate_packed(bytes,status)
        call self%positions%acquire(status,promised=bytes)
    end subroutine

    subroutine flush(self,h,b,structure,out,path)
        class(window_builder), intent(inout) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(inout) :: structure
        type(stream_writer), intent(inout) :: out
        character(*), intent(in) :: path
        integer :: n,groups,next,m,field,previous
        integer(int64) :: first
        integer(int64) :: started,offset,sorted_at,indexed_at,prepared_at,pack_started,pack_ticks,finished
        type(stream_write_metrics) :: before
        if (structure%pending==0) return
        started=stage_clock()
        before=out%metrics
        pack_ticks=0
        n=self%used
        call prepare_sort(self)
        call self%inputs%touch(20_int64*n)
        call structure%storage%touch(4_int64*(int(structure%completed,int64)+structure%pending))
        call first_pass(self)
        call self%sorting%touch(20_int64*n)
        call finish_sort(self)
        sorted_at=stage_clock()
        call discover_keys(self,groups,next)
        call self%directory%touch(8_int64*groups)
        previous = self%unique
        call merge_keys(self,groups,next)
        if (self%unique>previous) call self%dictionary%touch(12_int64*self%unique)
        call pack_window_directory(self%words,groups,next,field)
        call self%directory%touch(4_int64*abs(field))
        indexed_at=stage_clock()
        call prepare_output(self,h,structure,path,field)
        prepared_at=stage_clock()
        call write_rows(out,structure,n,groups,field)
        offset=out%tell()
        call write_directory(self,out,field)
        self%directories=self%directories+(out%tell()-offset)
        offset=out%tell()
        do first=1,n,h%segment_capacity
            m=int(min(n-first+1,int(h%segment_capacity,int64)))
            pack_started=stage_clock()
            call pack_positions(self,first,m)
            if (profile_enabled) pack_ticks=pack_ticks+(stage_clock()-pack_started)
            if (first==1) call self%positions%touch(3_int64*m)
            call write_segment(self,out,first,m)
        end do
        call require_stream(out)
        self%payload=self%payload+(out%tell()-offset)
        call complete_window(self,b,structure)
        call self%inputs%reusable()
        call self%sorting%reusable()
        call self%directory%reusable()
        call self%positions%reusable()
        call structure%storage%touch(4_int64*structure%completed)
        if (.not.profile_enabled) return
        finished=stage_clock()
        call record_stage_seconds("window_sort_and_write",self%block,stage_seconds(finished-started), &
            int(n,int64),storage="window")
        call record_stage_seconds("window_sort",self%block,stage_seconds(sorted_at-started),int(n,int64),storage="detail")
        call record_stage_seconds("window_dictionary",self%block,stage_seconds(indexed_at-sorted_at), &
            int(groups,int64),storage="detail")
        call record_stage_seconds("window_preflight",self%block,stage_seconds(prepared_at-indexed_at),storage="detail")
        call record_stage_seconds("window_pack",self%block,stage_seconds(pack_ticks),int(n,int64),storage="detail")
        ! Append includes the stream writes caused by draining buffers. The bytes may
        ! include a tail from the preceding window. No additional flush is introduced.
        call record_stage_seconds("window_append",self%block,stage_seconds(finished-prepared_at-pack_ticks),storage="detail")
        call record_stage_seconds("window_write_calls",self%block,stage_seconds(out%metrics%ticks-before%ticks), &
            out%metrics%calls-before%calls,storage="stream")
        call record_stage_seconds("window_write_bytes",self%block,0.0_real64,out%metrics%bytes-before%bytes,storage="stream")
    end subroutine

    subroutine finish(self,output,structure)
        class(window_builder), intent(inout) :: self
        type(angular_writer), intent(inout) :: output
        type(sparse_columns), intent(inout) :: structure
        integer :: status
        integer(int64) :: started
        associate(h=>output%header,b=>output%current,out=>output%stream,path=>output%staging_path)
            call self%flush(h,b,structure,out,path)
            started=stage_clock()
            call prepare_labels(self,b,structure,out)
            call output%labels%request('window_labels',self%rank,self%block,4_int64*self%unique)
            call allocate_labels(self,b,status)
            call output%labels%acquire(status,promised=4_int64*self%unique)
            call fill_labels(self,h,b,out,path,status)
            call output%labels%touch()
            call write_labels(self,b,out)
            call record_stage_seconds("window_block_finalize",self%block,stage_seconds(stage_clock()-started), &
                b%group_count,storage="formal")
            call record_stage_seconds("window_peak_bytes",self%block,0.0_real64,self%peak,storage="window")
            call record_stage_seconds("sort_formal_payload_bytes",self%block,0.0_real64,self%payload,storage="window")
            call record_stage_seconds("sort_formal_directory_bytes",self%block,0.0_real64, &
                self%directories+(b%block_end-b%directory_offset),storage="window")
            call record_stage_seconds("sort_formal_sparse_bytes",self%block,0.0_real64, &
                b%directory_offset-b%sparse_offset-self%payload-self%directories,storage="window")
            call clear_window(self)
            call self%inputs%release()
            call self%dictionary%release()
        end associate
    end subroutine
end module angular_window_writer
