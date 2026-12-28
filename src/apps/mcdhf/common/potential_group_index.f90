! Optional rank-local indexes. Neither index owns coefficients or changes their insertion order.
module potential_group_index
    use iso_fortran_env, only: int64
    use grasp_parameters, only: max_orbitals, orbital_index_radix
    use memory_ledger, only: memory_object
    use memory_budget, only: checked_product, checked_add
    use angular_reader, only: decode_mcp_label
    use input_error_handling, only: fail_file_io
    implicit none (type, external)
    private
    public :: configure_potential_index, index_demand, potential_index
    integer, parameter, public :: da=1, ya=2, xa=3
    character(*), parameter :: default_index_mode="both"
    character(8), protected, public :: index_mode=default_index_mode

    type :: potential_index
        integer :: n=0, column(max_orbitals)=0
        integer(int64) :: entries=0, lookup_bytes=0, bitmap_bytes=0
        type(memory_object) :: lookup,bitmap
        integer, allocatable :: slots(:)
        integer(int64), allocatable :: bits(:,:)
    contains
        procedure :: build
        procedure :: clear
        procedure :: next_match
        procedure :: start_channel
        procedure :: find
        procedure :: remember
        procedure, private :: key
    end type
contains
    subroutine configure_potential_index()
        integer :: status
        call get_environment_variable("RELATOM_POTENTIAL_INDEX",index_mode,status=status)
        if (status==1) index_mode=default_index_mode
        if ((status/=0 .and. status/=1) .or. .not.any(index_mode==["scan  ","lookup","bitmap","both  "])) &
            call fail_file_io("RELATOM_POTENTIAL_INDEX",status,"Expected scan, lookup, bitmap or both")
    end subroutine

    pure integer(int64) function lookup_size(n) result(bytes)
        integer, intent(in) :: n
        integer(int64) :: width
        width=n
        bytes=4_int64*(width+width**2+width**3)
    end function

    pure integer(int64) function bitmap_size(groups,columns) result(bytes)
        integer(int64), intent(in) :: groups
        integer, intent(in) :: columns
        integer(int64) :: words
        words=groups/64+merge(1,0,mod(groups,64_int64)/=0)
        bytes=checked_product(words,8_int64*columns)
    end function

    integer(int64) function index_demand(groups,n,columns) result(bytes)
        integer(int64), intent(in) :: groups
        integer, intent(in) :: n,columns
        bytes=0
        if (index_mode=="lookup" .or. index_mode=="both") bytes=lookup_size(n)
        if (index_mode=="bitmap" .or. index_mode=="both") bytes=checked_add(bytes,bitmap_size(groups,columns))
    end function

    subroutine clear(self)
        class(potential_index), intent(inout) :: self
        if (allocated(self%slots)) deallocate(self%slots)
        if (allocated(self%bits)) deallocate(self%bits)
        call self%lookup%release()
        call self%bitmap%release()
        self%n=0
        self%column=0
        self%entries=0
        self%lookup_bytes=0
        self%bitmap_bytes=0
    end subroutine

    ! The table already exists. Allocate the small coefficient lookup first.
    ! A refused or failed optional allocation always leaves a usable scan path.
    subroutine build(self,labels,bounds,stored,required,available,rank)
        integer, optional, intent(in) :: rank
        class(potential_index), intent(inout) :: self
        integer, intent(in) :: labels(:)
        integer(int64), intent(in) :: bounds(:,31:,:),stored,available
        logical, intent(in) :: required(:)
        integer :: c,b,i,j,digits(4),col,status
        integer(int64) :: bytes,g,word
        call self%clear()
        self%n=size(required)
        self%entries=stored
        if (index_mode=="scan" .or. stored==0) return
        if (self%n<1 .or. self%n>max_orbitals .or. stored<0 .or. stored>size(labels,kind=int64)) &
            call fail_file_io("Potential index",0,"Invalid table size or orbital count")
        if (index_mode=="lookup" .or. index_mode=="both") then
            bytes=lookup_size(self%n)
            if (bytes<=available) then
                if (present(rank)) call self%lookup%request('potential_lookup',rank,0,bytes)
                allocate(self%slots(bytes/4),stat=status)
                call self%lookup%acquire(status)
                if (status==0) self%lookup_bytes=bytes
            end if
        end if
        if (index_mode/="bitmap" .and. index_mode/="both") return
        bytes=bitmap_size(stored,count(required))
        if (bytes<=0 .or. bytes>available-self%lookup_bytes) return
        if (present(rank)) call self%bitmap%request('potential_bitmap',rank,0,bytes)
        allocate(self%bits((stored-1)/64+1,count(required)),stat=status)
        call self%bitmap%acquire(status,promised=bytes)
        if (status/=0) return
        self%bitmap_bytes=bytes
        self%bits=0
        call self%bitmap%touch()
        col=0
        do i=1,self%n
            if (.not.required(i)) cycle
            col=col+1
            self%column(i)=col
        end do
        do b=1,size(bounds,3)
            do c=31,ubound(bounds,2)
                if (bounds(1,c,b)<1 .or. bounds(2,c,b)>stored .or. bounds(1,c,b)>bounds(2,c,b)+1) &
                    call fail_file_io("Potential bitmap",0,"Invalid group range",b)
                do g=bounds(1,c,b),bounds(2,c,b)
                    call decode_mcp_label(labels(g),c==31,digits)
                    word=(g-1)/64+1
                    do j=1,merge(2,4,c==31)
                        if (digits(j)<1 .or. digits(j)>self%n) &
                            call fail_file_io("Potential bitmap",0,"Invalid orbital label",b)
                        col=self%column(digits(j))
                        if (col>0) self%bits(word,col)=ibset(self%bits(word,col),int(mod(g-1,64_int64)))
                    end do
                end do
            end do
        end do
    end subroutine

    ! Cursor is the last consumed group. Each call stays within one (block,channel) range,
    ! even when two such ranges share a word. Visit repeated orbital labels only once.
    logical function next_match(self,col,cursor,last) result(found)
        class(potential_index), intent(in) :: self
        integer, intent(in) :: col
        integer(int64), intent(inout) :: cursor
        integer(int64), intent(in) :: last
        integer(int64) :: word,mask
        integer :: bit
        found=.false.
        do while (cursor<last)
            word=cursor/64+1
            bit=int(mod(cursor,64_int64))
            mask=shiftr(self%bits(word,col),bit)
            if (mask/=0) then
                cursor=cursor+trailz(mask)+1
                found=cursor<=last
                if (.not.found) cursor=last
                return
            end if
            cursor=min(last,64*word)
        end do
    end function

    ! The low radix digit of YA and XA is the multipole, fixed in the outer loop.
    ! Compress the remaining physical orbital digits using n rather than the file radix.
    integer function key(self,kind,label) result(position)
        class(potential_index), intent(in) :: self
        integer, intent(in) :: kind,label
        integer :: digits,first,second,source
        position=label
        if (kind==da) return
        digits=label/orbital_index_radix
        first=mod(digits,orbital_index_radix)
        digits=digits/orbital_index_radix
        second=mod(digits,orbital_index_radix)
        position=self%n+first+self%n*(second-1)
        if (kind==xa) then
            source=digits/orbital_index_radix
            position=position+self%n**2*source
        end if
    end function

    integer function find(self,kind,label) result(position)
        class(potential_index), intent(in) :: self
        integer, intent(in) :: kind,label
        position=self%slots(self%key(kind,label))
    end function

    subroutine remember(self,kind,label,position)
        class(potential_index), intent(inout) :: self
        integer, intent(in) :: kind,label,position
        integer :: i
        i=self%key(kind,label)
        ! A first-block append may duplicate a diagonal or another entry.
        ! All later linear searches would have found the first occurrence.
        if (self%slots(i)==0) self%slots(i)=position
    end subroutine

    subroutine start_channel(self,k,y_labels,x_labels)
        class(potential_index), intent(inout) :: self
        integer, intent(in) :: k,y_labels(:),x_labels(:)
        integer :: i
        self%slots(self%n+1:)=0
        call self%lookup%observe_prefix(self%lookup_bytes)
        do i=1,size(y_labels)
            if (mod(y_labels(i),orbital_index_radix)==k) call self%remember(ya,y_labels(i),i)
        end do
        do i=1,size(x_labels)
            if (mod(x_labels(i),orbital_index_radix)==k) call self%remember(xa,x_labels(i),i)
        end do
    end subroutine
end module potential_group_index
