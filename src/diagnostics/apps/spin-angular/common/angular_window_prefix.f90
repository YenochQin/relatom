module angular_window_prefix
    use angular_prefix_reader, only: prefix_input,import_prefix
    use angular_window_writer, only: window_builder
    use angular_output, only: angular_writer,angular_parent
    use angular_columns, only: sparse_columns
    use iso_fortran_env, only: int64
    use angular_prefix_reader, only: allocate_decode,allocate_encoded,map_keys
    use angular_window_storage, only: reader_storage,load_window_index
    use binary_stream_codec, only: checked_align8
    use memory_ledger, only: memory_object
    use rangular_profile, only: stage_clock,record_stage
    implicit none (type, external)
    private
    public :: import_window_prefix

    type, extends(prefix_input) :: observed_prefix
        type(reader_storage) :: index
        type(memory_object) :: decode,encoded
    contains
        procedure :: read_index
        procedure :: prepare
        procedure :: transfer_window
    end type
contains
    subroutine import_window_prefix(tiles,output,parent,structure)
        type(window_builder), intent(inout) :: tiles
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: parent
        type(sparse_columns), intent(inout) :: structure
        type(observed_prefix) :: input
        call import_prefix(input,tiles,output,parent,structure)
        if (input%b%local_columns==0) return
        call tiles%dictionary%touch(12_int64*tiles%unique)
        call tiles%inputs%touch(20_int64*tiles%used)
    end subroutine

    subroutine read_index(self,parent)
        class(observed_prefix), intent(inout) :: self
        type(angular_parent), intent(in) :: parent
        call load_window_index(parent%dataset%file,self%b,parent%block,self%index)
    end subroutine

    subroutine prepare(self,tiles,parent,cap)
        class(observed_prefix), intent(inout) :: self
        type(window_builder), intent(inout) :: tiles
        type(angular_parent), intent(in) :: parent
        integer, intent(in) :: cap
        integer :: n,status
        n=int(self%b%group_count)
        call tiles%dictionary%request('dictionary',tiles%rank,tiles%block,12_int64*n)
        call self%decode%request('prefix_decode',tiles%rank,tiles%block,8_int64*n+12_int64*cap)
        call allocate_decode(self,tiles,cap,status)
        call tiles%dictionary%acquire(status,promised=12_int64*n)
        call self%decode%acquire(status)
        call self%encoded%request('prefix_encoded',tiles%rank,tiles%block,checked_align8(3_int64*cap)+8_int64*cap)
        call allocate_encoded(self,cap,tiles%block,status)
        call self%encoded%acquire(status)
        call map_keys(self,tiles,parent,status)
        call tiles%dictionary%touch()
    end subroutine

    subroutine transfer_window(self,tiles,output,parent,structure)
        class(observed_prefix), intent(inout) :: self
        type(window_builder), intent(inout) :: tiles
        type(angular_writer), intent(inout) :: output
        type(angular_parent), intent(in) :: parent
        type(sparse_columns), intent(inout) :: structure
        integer(int64) :: started
        started=stage_clock()
        call self%prefix_input%transfer_window(tiles,output,parent,structure)
        associate(w=>self%w)
            if (self%copy) then
                tiles%directories=tiles%directories+(w%payload-w%directory)
                tiles%payload=tiles%payload+(w%after-w%payload)
                call record_stage("window_prefix_copy",tiles%block,started,int(w%records,int64),storage="window")
            else
                call record_stage("window_prefix_tail",tiles%block,started,int(w%records,int64),storage="window")
            end if
        end associate
    end subroutine
end module angular_window_prefix
