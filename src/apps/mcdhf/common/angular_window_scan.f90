! The calculation owns the traversal, the order of additions and all
! integrity checks. A scan holds only one encoded segment and density slice.
module angular_window_scan
    use iso_fortran_env, only: int64,real64
    use angular_solver_input, only: angular_input
    use angular_reader, only: decode_mcp_label
    use angular_sparse_storage, only: window_width,sparse_is_diagonal_position
    use angular_window_storage, only: window_extent,read_extent,read_window_segment,read_words,window_group_cursor
    use binary_stream_codec, only: checked_align8
    use input_error_handling, only: fail_file_io
    use radial_operations, only: integrate_one_electron_radial, calculate_slater_radial_integral
    use sparse_density, only: direct_density,density_policy
    implicit none (type,external)
    private
    public :: walk_windows, select_groups, density_slice

    type, public :: group_sums
        real(real64), allocatable :: values(:)
        logical, allocatable :: selected(:)
    end type

    type, public :: window_scan
        type(group_sums) :: groups
        type(direct_density) :: lookup
        integer :: block,n,cap,width,base,prior_pos,column_index,length
        logical :: direct,resident,assembly
        integer(int64) :: full_size
        integer, allocatable :: words(:),positions(:)
        logical, allocatable :: diagonal(:)
        real(real64), allocatable :: values(:),density(:)
        character(:), allocatable :: buffer
    contains
        procedure :: allocate_groups
        procedure :: prepare_groups
        procedure :: allocate_segments
        procedure :: directory
        procedure :: fill_density
        procedure :: segment
        procedure :: contract
        procedure :: begin_group, finish => finish_group
    end type
contains
    subroutine allocate_groups(self)
        class(window_scan), intent(inout) :: self
        integer :: status
        allocate(self%groups%values(self%n),self%groups%selected(self%n),stat=status)
        if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate group table",self%block)
        self%groups%values=0
        self%groups%selected=.false.
    end subroutine

    subroutine prepare_groups(self,required,only_channel)
        class(window_scan), intent(inout) :: self
        logical, optional, intent(in) :: required(:)
        integer, optional, intent(in) :: only_channel
        call select_groups(self%groups,self%assembly,required,only_channel)
    end subroutine

    subroutine select_groups(result,assembly,required,only_channel)
        type(group_sums), intent(inout) :: result
        logical, intent(in) :: assembly
        logical, optional, intent(in) :: required(:)
        integer, optional, intent(in) :: only_channel
        integer :: c,g,orbitals(4)
        associate(b=>angular_input%current,h=>angular_input%file%header)
            do c=31,32+h%max_multipole_rank
                if (present(only_channel)) then
                    if (c/=only_channel) cycle
                end if
                do g=int(b%channel_offsets(c-30))+1,int(b%channel_offsets(c-29))
                    call decode_mcp_label(b%labels(g),c==31,orbitals)
                    if (assembly) then
                        if (c==31) then
                            result%values(g)=integrate_one_electron_radial(orbitals(1),orbitals(2),0)
                        else
                            result%values(g)=calculate_slater_radial_integral(orbitals(1),orbitals(2), &
                                orbitals(3),orbitals(4),c-32)
                        end if
                        result%selected(g)=.true.
                    else
                        result%selected(g)=any(required(orbitals))
                    end if
                end do
            end do
        end associate
    end subroutine

    subroutine allocate_segments(self)
        class(window_scan), intent(inout) :: self
        integer :: status
        if (.not.self%resident) then
            allocate(self%words(2_int64*self%n),self%positions(self%cap),self%values(self%cap),stat=status)
            if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate segment",self%block)
            allocate(character(self%full_size) :: self%buffer,stat=status)
            if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate encoded segment",self%block)
        end if
        if (.not.self%assembly.and..not.self%direct) then
            allocate(self%density(self%width),self%diagonal(self%width),stat=status)
            if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate density slice",self%block)
        end if
    end subroutine

    subroutine directory(self,cursor,w)
        class(window_scan), intent(inout) :: self
        integer(int64), intent(in) :: cursor
        type(window_extent), intent(out) :: w
        call read_extent(angular_input%file,angular_input%current,self%block,self%base,cursor,w)
        call read_words(angular_input%file%unit,w%directory,self%words(:w%words),self%block)
    end subroutine

    subroutine fill_density(self,n)
        class(window_scan), intent(inout) :: self
        integer, intent(in) :: n
        call density_slice(self%lookup,self%base,n,self%column_index,self%density,self%diagonal)
    end subroutine

    subroutine density_slice(lookup,base,n,local,density,diagonal)
        type(direct_density), intent(in) :: lookup
        integer, intent(in) :: base,n
        integer, intent(inout) :: local
        real(real64), intent(out) :: density(:)
        logical, intent(out) :: diagonal(:)
        integer :: i,row,column
        associate(b=>angular_input%current,h=>angular_input%file%header)
            do i=1,n
                do while (base+i>b%column_ends(local+1))
                    local=local+1
                end do
                column=h%rank+1+(local-1)*h%rank_count
                row=b%row_indices(base+i)
                diagonal(i)=row==column
                density(i)=lookup%element(row,column)
            end do
        end associate
    end subroutine

    subroutine segment(self,seg,segment_size,w)
        class(window_scan), intent(inout) :: self
        integer, intent(in) :: seg,segment_size
        type(window_extent), intent(in) :: w
        call read_window_segment(angular_input%file%unit,self%block,w%payload+seg*self%full_size,w%rows, &
            self%positions(:segment_size),self%values(:segment_size),self%buffer)
    end subroutine

    subroutine begin_group(self,index,acc)
        class(window_scan), intent(inout) :: self
        integer, intent(in) :: index
        real(real64), intent(out) :: acc
        self%prior_pos=0
        acc=self%groups%values(index)
    end subroutine

    subroutine finish_group(self,index,acc)
        class(window_scan), intent(inout) :: self
        integer, intent(in) :: index
        real(real64), intent(in) :: acc
        if (.not.self%assembly) self%groups%values(index) = acc
    end subroutine

    subroutine contract(self,pos,coeff,lo,hi,acc,matrix)
        class(window_scan), intent(inout) :: self
        integer, intent(in) :: pos(:),lo,hi
        real(real64), intent(in) :: coeff(:)
        real(real64), intent(inout) :: acc
        real(real64), optional, intent(inout) :: matrix(:)
        integer :: p,i
        real(real64) :: term,element
        logical :: is_diag

        if (present(matrix)) then
            do i=lo,hi
                p=self%base+pos(i)
                matrix(p)=matrix(p)+acc*coeff(i)
            end do
        else
            do i=lo,hi
                p=pos(i)
                if (self%direct) then
                    call self%lookup%lookup(self%base+p,element,is_diag)
                else
                    element=self%density(p)
                    is_diag=self%diagonal(p)
                end if
                term=element*coeff(i)
                if (.not.is_diag) term=term+term
                acc=acc+term
            end do
        end if
    end subroutine

    subroutine walk_windows(scan,block,batch,matrix,eol,required,only_channel)
        class(window_scan), intent(inout) :: scan
        integer, intent(in) :: block,batch
        real(real64), optional, intent(inout) :: matrix(:)
        logical, optional, intent(in) :: eol,required(:)
        integer, optional, intent(in) :: only_channel
        type(window_extent) :: w
        type(window_group_cursor) :: entry
        integer :: group,index,consumed,offset,seg,loaded,first,last
        integer :: step,segment_size,discovered,window_number
        logical :: ready
        integer(int64) :: cursor,total
        real(real64) :: acc

        scan%block=block
        scan%assembly=present(matrix)
        scan%resident=allocated(angular_input%resident)
        if (present(eol)) scan%lookup%eol=eol
        scan%lookup%block=block
        scan%direct=.not.scan%assembly.and.density_policy=="direct"
        if (batch<1.or.angular_input%block/=block.or.(.not.scan%assembly.and..not.present(required))) &
            call fail_file_io("Window scan",0,"Invalid scan request",block)
        associate(b=>angular_input%current,h=>angular_input%file%header)
            scan%n=int(b%group_count)
            scan%width=int(min(int(window_width(h),int64),b%sparse_positions))
            scan%cap=h%segment_capacity
            scan%full_size=checked_align8(3_int64*scan%cap)+8_int64*scan%cap
            call scan%allocate_groups()
            call scan%prepare_groups(required,only_channel)
            if (present(only_channel)) then
                if (.not.any(scan%groups%selected)) return
            end if
            call scan%allocate_segments()
            discovered=0
            scan%base=0
            cursor=b%data_offset
            total=0
            scan%column_index=1
            window_number=0
            do while (scan%base<b%sparse_positions)
                if (scan%resident) then
                    window_number=window_number+1
                    w=angular_input%resident(block)%windows(window_number)%extent
                else
                    call scan%directory(cursor,w)
                    entry=window_group_cursor(discovered=discovered)
                end if
                offset=0
                loaded=-1
                ready=.false.
                do group=1,w%groups
                    if (scan%resident) then
                        associate(data=>angular_input%resident(block)%windows(window_number))
                            index=data%group_index(group)
                            scan%length=data%group_length(group)
                        end associate
                    else
                        call entry%advance(w,b,scan%words,block)
                        index=entry%index
                        scan%length=entry%length
                    end if
                    if (.not.scan%groups%selected(index)) then
                        offset=offset+scan%length
                        cycle
                    end if
                    if (.not.scan%assembly .and. .not.scan%direct .and. .not.ready) then
                        call scan%fill_density(w%rows)
                        ready=.true.
                    end if
                    call scan%begin_group(index,acc)
                    consumed=0
                    if (scan%resident) then
                        associate(data=>angular_input%resident(block)%windows(window_number))
                            call scan%contract(data%positions,data%values,offset+1,offset+scan%length,acc,matrix)
                        end associate
                        offset=offset+scan%length
                        consumed=scan%length
                    end if
                    do while (consumed<scan%length)
                        seg=offset/scan%cap
                        segment_size=min(scan%cap,w%records-seg*scan%cap)
                        if (seg/=loaded) then
                            call scan%segment(seg,segment_size,w)
                            loaded=seg
                        end if
                        first=mod(offset,scan%cap)+1
                        step=min(scan%length-consumed,segment_size-first+1,batch)
                        last=first+step-1
                        call check_positions(scan,index,first,last)
                        call scan%contract(scan%positions,scan%values,first,last,acc,matrix)
                        offset=offset+step
                        consumed=consumed+step
                    end do
                    call scan%finish(index,acc)
                end do
                if (.not.scan%resident) then
                    call entry%finish(w,block)
                    discovered=entry%discovered
                end if
                if (offset/=w%records) call fail_file_io("Window scan",0,"Bad window totals",block)
                scan%base=scan%base+w%rows
                cursor=w%after
                total=total+offset
            end do
            if (cursor/=b%directory_offset .or. total/=b%contribution_count .or. (.not.scan%resident .and. discovered/=scan%n)) &
                call fail_file_io("Window scan",0,"Incomplete block",block)
        end associate
    end subroutine

    subroutine check_positions(scan,index,first,last)
        class(window_scan), intent(inout) :: scan
        integer, intent(in) :: index,first,last
        integer :: i,p
        do i=first,last
            p=scan%positions(i)
            if (p<scan%prior_pos) call fail_file_io("Window scan",0,"Decreasing group position",scan%block)
            if (index<=angular_input%current%channel_offsets(2)) then
                if (sparse_is_diagonal_position(angular_input%current,int(scan%base+p,int64))) &
                    call fail_file_io("Window scan",0,"Diagonal T entry",scan%block)
            end if
            scan%prior_pos=p
        end do
    end subroutine
end module angular_window_scan
