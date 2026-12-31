! Instrument real scan operations. No secondary file read is used for accounting.
module angular_window_operations
    use iso_fortran_env, only: int64,real64
    use angular_window_scan, only: group_sums, window_scan, walk_windows
    use angular_window_storage, only: window_extent
    use angular_solver_input, only: angular_input
    use sparse_density, only: direct_density
    use memory_ledger, only: memory_object
    use binary_stream_codec, only: checked_align8
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: window_result, evaluate_windows, wall_clock

    abstract interface
        function wall_clock() result(seconds)
            import real64
            implicit none (type, external)
            real(real64) :: seconds
        end function
    end interface

    type, extends(group_sums) :: window_result
        type(memory_object) :: sums,absolute_sums
        real(real64), allocatable :: absolute(:)
        integer(int64) :: contributions=0,evaluations=0,density_bytes=0,skipped_bytes=0,largest=0
        real(real64) :: directory_time=0,radial_time=0,density_time=0,payload_time=0
    end type

    type, extends(window_scan) :: observed_scan
        type(window_result), pointer :: record
        procedure(wall_clock), pointer, nopass :: clock
        type(memory_object) :: decoded,encoded,slice
        logical :: track=.false., first_read=.true.
        real(real64) :: absolute_sum
    contains
        procedure :: allocate_groups
        procedure :: prepare_groups
        procedure :: allocate_segments
        procedure :: directory
        procedure :: fill_density
        procedure :: segment
        procedure :: begin_group
        procedure :: contract
        procedure :: finish
    end type
contains
    subroutine evaluate_windows(block,result,clock,batch,matrix,eol,required,only_channel,flips,absolute)
        integer, intent(in) :: block,batch
        type(window_result), target, intent(out) :: result
        procedure(wall_clock) :: clock
        real(real64), optional, intent(inout) :: matrix(:)
        logical, optional, intent(in) :: eol,required(:),absolute
        integer, optional, intent(in) :: only_channel,flips(2)
        type(observed_scan) :: scan

        scan%clock => clock
        scan%record => result
        if (present(flips)) scan%lookup%phase_orbitals = flips
        if (present(absolute)) scan%track=absolute
        call walk_windows(scan,block,batch,matrix,eol,required,only_channel)
        if (result%evaluations>0) call scan%slice%touch((8_int64+storage_size(.true.)/8)* &
            min(result%evaluations,int(scan%width,int64)))
        if (scan%direct) result%evaluations=scan%lookup%evaluations
        call move_alloc(scan%groups%values,result%values)
        call move_alloc(scan%groups%selected,result%selected)
    end subroutine

    subroutine allocate_groups(self)
        class(observed_scan), intent(inout) :: self
        integer :: status,rank
        integer(int64) :: bytes

        rank = angular_input%file%header%rank
        bytes = (8_int64+storage_size(.true.)/8)*self%n
        associate(result=>self%record)
            call result%sums%request("scan_sums",rank,self%block,bytes)
            call self%window_scan%allocate_groups()
            call result%sums%acquire(0,promised=bytes)
            if (self%track) then
                bytes=8_int64*self%n
                call result%absolute_sums%request("absolute_sums",rank,self%block,bytes)
                allocate(result%absolute(self%n),stat=status)
                call result%absolute_sums%acquire(status,promised=bytes)
                if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate absolute sums",self%block)
                result%absolute=0
                call result%absolute_sums%touch()
            end if
            call result%sums%touch()
        end associate
    end subroutine

    subroutine prepare_groups(self,required,only_channel)
        class(observed_scan), intent(inout) :: self
        logical, optional, intent(in) :: required(:)
        integer, optional, intent(in) :: only_channel
        real(real64) :: started
        started = self%clock()
        call self%window_scan%prepare_groups(required,only_channel)
        if (self%assembly) self%record%radial_time=self%clock()-started
    end subroutine

    subroutine allocate_segments(self)
        class(observed_scan), intent(inout) :: self
        integer :: rank
        rank = angular_input%file%header%rank
        if (.not.self%resident) then
            call self%decoded%request("scan_decode",rank,self%block,8_int64*self%n+12_int64*self%cap)
            call self%encoded%request("scan_encoded",rank,self%block,self%full_size)
        end if
        if (.not.self%assembly.and..not.self%direct) then
            self%record%density_bytes = int(self%width,int64)*(8+storage_size(.true.)/8)
            call self%slice%request("density_slice",rank,self%block,self%record%density_bytes)
        end if
        call self%window_scan%allocate_segments()
        if (.not.self%resident) then
            call self%decoded%acquire(0)
            call self%encoded%acquire(0)
        end if
        if (allocated(self%density)) call self%slice%acquire(0)
    end subroutine

    subroutine directory(self,cursor,w)
        class(observed_scan), intent(inout) :: self
        integer(int64), intent(in) :: cursor
        type(window_extent), intent(out) :: w
        real(real64) :: started
        started=self%clock()
        call self%window_scan%directory(cursor,w)
        self%record%directory_time=self%record%directory_time+(self%clock()-started)
        angular_input%directory_bytes=angular_input%directory_bytes+16+checked_align8(4_int64*w%words)
        self%record%skipped_bytes=self%record%skipped_bytes+(w%after-w%payload)
        self%first_read=.true.
    end subroutine

    subroutine fill_density(self,n)
        class(observed_scan), intent(inout) :: self
        integer, intent(in) :: n
        real(real64) :: started
        started=self%clock()
        call self%window_scan%fill_density(n)
        self%record%density_time=self%record%density_time+(self%clock()-started)
        self%record%evaluations=self%record%evaluations+n
    end subroutine

    subroutine segment(self,seg,segment_size,w)
        class(observed_scan), intent(inout) :: self
        integer, intent(in) :: seg,segment_size
        type(window_extent), intent(in) :: w
        integer(int64) :: bytes
        real(real64) :: started
        bytes=checked_align8(3_int64*segment_size)+8_int64*segment_size
        started=self%clock()
        call self%window_scan%segment(seg,segment_size,w)
        self%record%payload_time=self%record%payload_time+(self%clock()-started)
        if (self%first_read) call self%encoded%observe_prefix(bytes)
        self%first_read=.false.
        self%record%skipped_bytes=self%record%skipped_bytes-bytes
        angular_input%payload_bytes=angular_input%payload_bytes+bytes
        angular_input%reads=angular_input%reads+1
    end subroutine

    subroutine begin_group(self,index,acc)
        class(observed_scan), intent(inout) :: self
        integer, intent(in) :: index
        real(real64), intent(out) :: acc
        call self%window_scan%begin_group(index,acc)
        self%record%largest=max(self%record%largest,int(self%length,int64))
        self%record%contributions=self%record%contributions+self%length
        if (self%track) self%absolute_sum=self%record%absolute(index)
    end subroutine

    subroutine contract(self,pos,coeff,lo,hi,acc,matrix)
        class(observed_scan), intent(inout) :: self
        integer, intent(in) :: pos(:),lo,hi
        real(real64), intent(in) :: coeff(:)
        real(real64), intent(inout) :: acc
        real(real64), optional, intent(inout) :: matrix(:)
        integer :: p,i
        logical :: is_diag
        real(real64) :: element,term
        type(direct_density) :: probe
        call self%window_scan%contract(pos,coeff,lo,hi,acc,matrix)
        if (.not.self%track.or.present(matrix)) return
        ! Absolute sums form a separate phase-probe observable. Preserve the
        ! ordinary accumulation, including its direct lookup count.
        if (self%direct) probe=self%lookup
        do i=lo,hi
            p=pos(i)
            if (self%direct) then
                call probe%lookup(self%base+p,element,is_diag)
            else
                element=self%density(p)
                is_diag=self%diagonal(p)
            end if
            term=element*coeff(i)
            if (.not.is_diag) term=term+term
            self%absolute_sum=self%absolute_sum+abs(term)
        end do
    end subroutine

    subroutine finish(self,index,acc)
        class(observed_scan), intent(inout) :: self
        integer, intent(in) :: index
        real(real64), intent(in) :: acc
        call self%window_scan%finish(index,acc)
        if (self%track) self%record%absolute(index)=self%absolute_sum
    end subroutine
end module angular_window_operations
