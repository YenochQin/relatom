! A publication owns at most one name, never the destination. No MPI dependency.
module binary_stream_publish
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_int, c_null_char
    use posix_services, only: rename_file, unlink_file, publish_exclusive, get_process_id, read_random_identity, &
        try_stream_lock, close_descriptor, check_target, sync_path
    use binary_stream_codec, only: stream_error, set_stream_error
    implicit none (type, external)
    private
    public :: stream_publication, clean_staging

    type :: stream_publication
        character(:), allocatable :: path, staging
        integer(c_int) :: lock = -1
        logical :: owned = .false., exclusive = .false., sync = .false., sealed = .false.
    contains
        procedure :: create
        procedure :: seal
        procedure :: publish
        procedure :: discard
    end type
contains
    ! Only reclaim the reserved sibling of this target while holding its lock.
    subroutine reserve(self, suffix, error)
        class(stream_publication), intent(inout) :: self
        character(*), intent(in) :: suffix
        type(stream_error), intent(inout) :: error
        integer :: status
        if (index(suffix,".part") /= 1 .or. index(suffix,"/") /= 0 .or. index(suffix,c_null_char) /= 0) then
            call set_stream_error(error,"Reserve",self%path,"Invalid staging suffix")
            return
        end if
        self%lock = try_stream_lock(self%path//".lock"//c_null_char)
        if (self%lock < 0) then
            call set_stream_error(error,"Lock",self%path,"Cannot lock stream for writing",-self%lock)
            return
        end if
        self%staging = self%path//suffix
        status = unlink_file(self%staging//c_null_char)
        if (status /= 0) call set_stream_error(error,"Remove interrupted stream",self%staging,"unlink failed",status)
    end subroutine

    subroutine clean_staging(path, suffix, error)
        character(*), intent(in) :: path, suffix
        type(stream_error), intent(inout) :: error
        type(stream_publication) :: file
        logical :: exists
        integer :: status
        character(512) :: message
        if (error%code /= 0) return
        inquire(file=path//suffix,exist=exists,iostat=status,iomsg=message)
        if (status /= 0) then
            call set_stream_error(error,"Probe staging file",path,message,status)
            return
        end if
        if (.not.exists) return
        file%path = path
        call reserve(file,suffix,error)
        call file%discard(error)
    end subroutine

    subroutine create(self, path, unit, error, fixed_suffix, exclusive_target, sync_on_publish)
        class(stream_publication), intent(out) :: self
        character(*), intent(in) :: path
        integer, intent(out) :: unit
        type(stream_error), intent(inout) :: error
        character(*), optional, intent(in) :: fixed_suffix
        logical, optional, intent(in) :: exclusive_target, sync_on_publish
        character(512) :: message
        character(64) :: suffix
        integer(int64) :: nonce(2)
        integer :: status

        unit = -1
        self%path = trim(path)
        if (present(exclusive_target)) self%exclusive = exclusive_target
        if (present(sync_on_publish)) self%sync = sync_on_publish
        if (len_trim(path) == 0 .or. index(path,c_null_char) /= 0) then
            call set_stream_error(error,"Create",path,"Invalid output path")
            return
        end if
        status = check_target(self%path//c_null_char)
        if (status /= 0) then
            call set_stream_error(error,"Create",path,"Not a regular output file or inaccessible parent",status)
            return
        end if
        if (present(fixed_suffix)) then
            call reserve(self,fixed_suffix,error)
            if (error%code /= 0) then
                call self%discard(error)
                return
            end if
        else
            call read_random_identity(nonce,status,message)
            if (status /= 0) then
                call set_stream_error(error,"Get stream identity",path,message,status)
                return
            end if
            write(suffix,'(".part.",i0,".",2z16.16)') get_process_id(),nonce
            ! Keep a unique sibling even when the destination already exhausts NAME_MAX.
            if (len(self%path)-index(self%path,"/",back=.true.)+len_trim(suffix) > 255) then
                self%staging = self%path(:index(self%path,"/",back=.true.))//trim(suffix)
            else
                self%staging = self%path//trim(suffix)
            end if
        end if
        open(newunit=unit,file=self%staging,access="stream",form="unformatted",status="new",action="readwrite", &
            iostat=status,iomsg=message)
        if (status /= 0) then
            unit = -1
            call set_stream_error(error,"Create staging file",self%staging,message,status)
            call self%discard(error)
            return
        end if
        self%owned = .true.
    end subroutine

    ! Check the closed file. Buffered runtimes can report a short write only here.
    subroutine seal(self, bytes, error)
        class(stream_publication), intent(inout) :: self
        integer(int64), intent(in) :: bytes
        type(stream_error), intent(inout) :: error
        integer(int64) :: actual
        integer :: status
        character(512) :: message
        if (.not.self%owned) call set_stream_error(error,"Seal","stream","No staging file")
        if (error%code /= 0) return
        inquire(file=self%staging,size=actual,iostat=status,iomsg=message)
        if (status /= 0) then
            call set_stream_error(error,"Measure closed stream",self%staging,message,status)
        else if (actual /= bytes) then
            write(message,'(a,i0,a,i0)') "Short or oversized stream: expected ",bytes,", found ",actual
            call set_stream_error(error,"Check file size",self%staging,message)
        else if (self%sync) then
            status = sync_path(self%staging//c_null_char)
            if (status /= 0) call set_stream_error(error,"Sync",self%staging,"fsync failed",status)
        end if
        self%sealed = error%code == 0
    end subroutine

    subroutine publish(self,error)
        class(stream_publication), intent(inout) :: self
        type(stream_error), intent(inout) :: error
        character(:), allocatable :: directory
        integer :: status, slash
        if (.not.self%sealed) call set_stream_error(error,"Publish","stream","Stream is not sealed")
        if (error%code == 0) then
            if (self%exclusive) then
                status = publish_exclusive(self%staging//c_null_char,self%path//c_null_char)
                if (status /= 0) call set_stream_error(error,"Publish exclusively",self%path, &
                    "Cannot create destination without overwriting",status)
            else
                status = rename_file(self%staging//c_null_char,self%path//c_null_char)
                if (status == 0) self%owned = .false.
                if (status /= 0) call set_stream_error(error,"Publish",self%path,"rename failed",status)
            end if
        end if
        call self%discard(error)
        if (error%code == 0 .and. self%sync) then
            slash = index(self%path,"/",back=.true.)
            directory = "."
            if (slash > 0) directory = self%path(:slash)
            status = sync_path(directory//c_null_char)
            if (status /= 0) call set_stream_error(error,"Sync parent",self%path, &
                "Published, but directory fsync failed",status)
        end if
    end subroutine

    subroutine discard(self,error)
        class(stream_publication), intent(inout) :: self
        type(stream_error), intent(inout) :: error
        integer :: status
        if (self%owned) then
            status = unlink_file(self%staging//c_null_char)
            if (status /= 0) call set_stream_error(error,"Discard",self%staging,"unlink failed",status)
            self%owned = .false.
        end if
        if (self%lock >= 0) then
            status = close_descriptor(self%lock)
            if (status /= 0) call set_stream_error(error,"Unlock",self%path,"close failed",status)
            self%lock = -1
        end if
        self%sealed = .false.
    end subroutine
end module binary_stream_publish
