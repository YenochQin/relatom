module angular_window_writer
    use iso_fortran_env, only: int64
    use angular_sparse_storage, only: angular_sparse_header,angular_sparse_block
    use binary_stream_writer, only: stream_writer,require_stream
    use angular_columns, only: sparse_columns
    use angular_output, only: angular_writer
    use angular_window_core
    implicit none (type, external)
    private
    public :: window_builder, selected_order

    type, extends(window_state) :: window_builder
    contains
        procedure :: flush
        procedure :: finish
    end type
contains
    subroutine flush(self,h,b,structure,out,path)
        class(window_builder), intent(inout) :: self
        type(angular_sparse_header), intent(in) :: h
        type(angular_sparse_block), intent(inout) :: b
        type(sparse_columns), intent(inout) :: structure
        type(stream_writer), intent(inout) :: out
        character(*), intent(in) :: path
        integer :: n,groups,next,m,field
        integer(int64) :: first

        if (structure%pending==0) return
        n=self%used
        call prepare_sort(self)
        call first_pass(self)
        call finish_sort(self)
        call discover_keys(self,groups,next)
        call merge_keys(self,groups,next)
        call pack_window_directory(self%words,groups,next,field)
        call prepare_output(self,h,structure,path,field)
        call write_rows(out,structure,n,groups,field)
        call write_directory(self,out,field)
        do first=1,n,h%segment_capacity
            m=int(min(n-first+1,int(h%segment_capacity,int64)))
            call pack_positions(self,first,m)
            call write_segment(self,out,first,m)
        end do
        call require_stream(out)
        call complete_window(self,b,structure)
    end subroutine

    subroutine finish(self,output,structure)
        class(window_builder), intent(inout) :: self
        type(angular_writer), intent(inout) :: output
        type(sparse_columns), intent(inout) :: structure
        integer :: status

        associate(h=>output%header,b=>output%current,out=>output%stream,path=>output%staging_path)
            call self%flush(h,b,structure,out,path)
            call prepare_labels(self,b,structure,out)
            call allocate_labels(self,b,status)
            call fill_labels(self,h,b,out,path,status)
            call write_labels(self,b,out)
            call clear_window(self)
        end associate
    end subroutine
end module angular_window_writer
