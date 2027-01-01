module angular_output
    use iso_fortran_env, only: int64,real64
    use angular_file_output, only: file_writer, angular_parent, generation_busy, allocate_channels, set_channels
    use angular_reader, only: angular_dataset
    use angular_sparse_storage, only: sparse_footer_bytes
    use memory_ledger, only: memory_object
    use rangular_profile, only: record_stage,stage_clock,record_stage_seconds,profile_enabled,stage_seconds
    implicit none (type, external)
    private
    public :: angular_parent, generation_busy
    type, public, extends(file_writer) :: angular_writer
        type(memory_object) :: channels,labels
    contains
        procedure :: open_stream
        procedure :: initialize_channels
        procedure :: close_block
        procedure :: prepare_completion
        procedure :: finish
        procedure :: publish
        procedure :: verify_publication
    end type
contains
    subroutine open_stream(self)
        class(angular_writer), intent(inout) :: self
        call self%file_writer%open_stream()
        self%stream%metrics%enabled=profile_enabled
    end subroutine

    subroutine initialize_channels(self)
        class(angular_writer), intent(inout) :: self
        integer :: status
        call self%channels%request('channels',self%header%rank,self%block,8_int64*(self%header%max_multipole_rank+3))
        call allocate_channels(self,status)
        call self%channels%acquire(status)
        call set_channels(self,status)
        call self%channels%touch()
    end subroutine

    subroutine close_block(self)
        class(angular_writer), intent(inout) :: self
        integer(int64) :: started
        started=stage_clock()
        call self%file_writer%close_block()
        call self%channels%release()
        call self%labels%release()
        call record_stage("formal_block_patch",self%block,started,storage="formal")
    end subroutine

    subroutine prepare_completion(self)
        class(angular_writer), intent(inout) :: self
        integer(int64) :: started
        started=stage_clock()
        call self%file_writer%prepare_completion()
        call record_stage("formal_header_and_size",0,started,storage="formal")
    end subroutine

    subroutine finish(self)
        class(angular_writer), intent(inout) :: self
        integer(int64) :: started
        started=stage_clock()
        call self%file_writer%finish()
        call record_stage("formal_footer_and_seal",0,started,storage="formal")
        associate(m=>self%stream%metrics)
            call record_stage_seconds("formal_write_calls",0,stage_seconds(m%ticks),m%calls,storage="stream")
            call record_stage_seconds("formal_write_bytes",0,0.0_real64,m%bytes,storage="stream")
            call record_stage_seconds("formal_longest_write",0,stage_seconds(m%longest),storage="stream")
            call record_stage_seconds("formal_flush_calls",0,stage_seconds(m%flush_ticks),m%flushes,storage="stream")
        end associate
    end subroutine

    subroutine publish(self)
        class(angular_writer), intent(inout) :: self
        integer(int64) :: started
        started=stage_clock()
        call self%file_writer%publish()
        call record_stage("formal_publish",0,started,storage="formal")
    end subroutine

    subroutine verify_publication(self,dataset)
        class(angular_writer), intent(in) :: self
        type(angular_dataset), intent(inout) :: dataset
        call self%file_writer%verify_publication(dataset)
        call record_stage_seconds("sort_formal_file_bytes",0,0.0_real64,self%header%footer_start+sparse_footer_bytes, &
            storage="verified")
    end subroutine
end module angular_output
