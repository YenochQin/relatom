! A scan visits windows in increasing local position order. Dictionary indices
! are canonical across windows, even though on-disk slots are discovery IDs.
module angular_window_operations
    use iso_fortran_env, only: int64,real64
    use memory_ledger, only: memory_object
    use angular_solver_input, only: angular_input
    use angular_reader, only: decode_mcp_label
    use angular_sparse_storage, only: window_width,sparse_is_diagonal_position
    use angular_window_storage, only: window_extent,read_extent,read_window_segment,read_words,window_group_cursor
    use binary_stream_codec, only: checked_align8
    use input_error_handling, only: fail_file_io
    use one_electron_radial_integral, only: integrate_one_electron_radial
    use slater_radial_integral, only: calculate_slater_radial_integral
    use sparse_density, only: density_phase,direct_density,density_policy
    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    implicit none (type,external)
    private
    public :: window_result,evaluate_windows,wall_clock

    abstract interface
        function wall_clock() result(seconds)
            import real64
            implicit none (type, external)
            real(real64) :: seconds
        end function
    end interface

    type :: window_result
        type(memory_object) :: sums,absolute_sums
        real(real64), allocatable :: values(:),absolute(:)
        logical, allocatable :: selected(:)
        integer(int64) :: contributions=0,evaluations=0,density_bytes=0,skipped_bytes=0,largest=0
        real(real64) :: directory_time=0
        real(real64) :: radial_time=0,density_time=0,payload_time=0
    end type
contains
    subroutine evaluate_windows(block,result,clock,batch,matrix,eol,required,only_channel,flips,absolute)
        integer, intent(in) :: block,batch
        type(window_result), intent(out) :: result
        procedure(wall_clock) :: clock
        real(real64), optional, intent(inout) :: matrix(:)
        logical, optional, intent(in) :: eol,required(:),absolute
        integer, optional, intent(in) :: only_channel,flips(2)
        integer :: c,g,n,status,orbitals(4),width,cap,base,column_index,phase(2)
        integer :: group,index,length,consumed,offset,seg,loaded,first,last
        integer :: prior_pos,step,segment_size,discovered,window_number
        integer, allocatable :: words(:),positions(:)
        logical, allocatable :: diagonal(:)
        logical :: assembly,ready,extended,track,direct,resident
        integer(int64) :: cursor,total,address,bytes,full_size
        character(:), allocatable :: buffer
        real(real64), allocatable :: values(:),density(:)
        real(real64) :: start,acc,scale,abs_acc
        type(memory_object) :: decoded,encoded,slice
        integer(int64) :: sum_bytes
        type(direct_density) :: lookup
        type(window_extent) :: w
        type(window_group_cursor) :: entry

        assembly=present(matrix)
        resident=allocated(angular_input%resident)
        extended=.false.
        if (present(eol)) extended=eol
        track=.false.
        if (present(absolute)) track=absolute
        phase=0
        if (present(flips)) phase=flips
        direct=.not.assembly .and. density_policy=="direct"
        lookup%block=block
        lookup%eol=extended
        lookup%phase_orbitals=phase
        if (batch<1 .or. angular_input%block/=block .or. (.not.assembly .and. .not.present(required))) &
            call fail_file_io("Window scan",0,"Invalid scan request",block)
        associate(b=>angular_input%current,h=>angular_input%file%header,unit=>angular_input%file%unit)
            n=int(b%group_count)
            width=int(min(int(window_width(h),int64),b%sparse_positions))
            cap=h%segment_capacity
            sum_bytes=(8_int64+storage_size(.true.)/8)*n
            call result%sums%request('scan_sums',h%rank,block,sum_bytes)
            allocate(result%values(n),result%selected(n),stat=status)
            call result%sums%acquire(status,promised=sum_bytes)
            if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate group table",block)
            if (track) then
                call result%absolute_sums%request('absolute_sums',h%rank,block,8_int64*n)
                allocate(result%absolute(n),stat=status)
                call result%absolute_sums%acquire(status,promised=8_int64*n)
                if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate absolute sums",block)
                result%absolute=0
                call result%absolute_sums%touch()
            end if
            result%values=0
            result%selected=.false.
            call result%sums%touch()
            discovered=0
            start=clock()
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
            if (assembly) result%radial_time=clock()-start
            if (present(only_channel)) then
                if (.not.any(result%selected)) return
            end if
            if (.not.resident) then
                full_size=checked_align8(3_int64*cap)+8_int64*cap
                call decoded%request('scan_decode',h%rank,block,8_int64*n+12_int64*cap)
                allocate(words(2_int64*n),positions(cap),values(cap),stat=status)
                call decoded%acquire(status)
                if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate segment",block)
                call encoded%request('scan_encoded',h%rank,block,full_size)
                allocate(character(full_size) :: buffer,stat=status)
                call encoded%acquire(status)
                if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate encoded segment",block)
            end if
            if (.not.assembly .and. .not.direct) then
                call slice%request('density_slice',h%rank,block,(8_int64+storage_size(.true.)/8)*width)
                allocate(density(width),diagonal(width),stat=status)
                call slice%acquire(status)
                if (status/=0) call fail_file_io("Window scan",status,"Cannot allocate density slice",block)
                result%density_bytes=int(width,int64)*(8+storage_size(.true.)/8)
            end if

            base=0
            cursor=b%data_offset
            total=0
            column_index=1
            window_number=0
            do while (base<b%sparse_positions)
                if (resident) then
                    window_number=window_number+1
                    w=angular_input%resident(block)%windows(window_number)%extent
                else
                    start=clock()
                    call read_extent(angular_input%file,b,block,base,cursor,w)
                    call read_words(unit,w%directory,words(:w%words),block)
                    result%directory_time=result%directory_time+(clock()-start)
                    angular_input%directory_bytes=angular_input%directory_bytes+16+checked_align8(4_int64*w%words)
                    result%skipped_bytes=result%skipped_bytes+(w%after-w%payload)
                    entry=window_group_cursor(discovered=discovered)
                end if
                offset=0
                loaded=-1
                ready=.false.
                do group=1,w%groups
                    if (resident) then
                        associate(data=>angular_input%resident(block)%windows(window_number))
                            index=data%group_index(group)
                            length=data%group_length(group)
                        end associate
                    else
                        call entry%advance(w,b,words,block)
                        index=entry%index
                        length=entry%length
                    end if
                    if (.not.result%selected(index)) then
                        offset=offset+length
                        cycle
                    end if
                    result%largest=max(result%largest,int(length,int64))
                    if (.not.assembly .and. .not.direct .and. .not.ready) then
                        start=clock()
                        call fill_slice(block,base,w%rows,column_index,extended,phase,density,diagonal)
                        result%density_time=result%density_time+(clock()-start)
                        result%evaluations=result%evaluations+w%rows
                        ready=.true.
                    end if
                    result%contributions=result%contributions+length
                    prior_pos=0
                    consumed=0
                    acc=result%values(index)
                    scale=acc
                    if (track) abs_acc=result%absolute(index)
                    if (resident) then
                        associate(data=>angular_input%resident(block)%windows(window_number))
                            call accumulate(data%positions,data%values,offset+1,offset+length)
                        end associate
                        offset=offset+length
                        consumed=length
                    end if
                    do while (consumed<length)
                        seg=offset/cap
                        segment_size=min(cap,w%records-seg*cap)
                        if (seg/=loaded) then
                            address=w%payload+seg*full_size
                            bytes=checked_align8(3_int64*segment_size)+8_int64*segment_size
                            start=clock()
                            call read_window_segment(unit,block,address,w%rows,positions(:segment_size), &
                                values(:segment_size),buffer)
                            result%payload_time=result%payload_time+(clock()-start)
                            if (loaded<0) call encoded%observe_prefix(bytes)
                            result%skipped_bytes=result%skipped_bytes-bytes
                            angular_input%payload_bytes=angular_input%payload_bytes+bytes
                            angular_input%reads=angular_input%reads+1
                            loaded=seg
                        end if
                        first=mod(offset,cap)+1
                        step=min(length-consumed,segment_size-first+1,batch)
                        last=first+step-1
                        call accumulate(positions,values,first,last)
                        offset=offset+step
                        consumed=consumed+step
                    end do
                    if (.not.assembly) result%values(index)=acc
                    if (track) result%absolute(index)=abs_acc
                end do
                if (.not.resident) then
                    call entry%finish(w,block)
                    discovered=entry%discovered
                end if
                if (offset/=w%records) call fail_file_io("Window scan",0,"Bad window totals",block)
                base=base+w%rows
                cursor=w%after
                total=total+offset
            end do
            if (result%evaluations>0) &
                call slice%touch((8_int64+storage_size(.true.)/8)*min(result%evaluations,int(width,int64)))
            if (direct) result%evaluations=lookup%evaluations
            if (cursor/=b%directory_offset .or. total/=b%contribution_count .or. (.not.resident .and. discovered/=n)) &
                call fail_file_io("Window scan",0,"Incomplete block",block)
        end associate
    contains
        ! Both readers visit each contribution in the same order. Resident records
        ! have already passed position and diagonal checks during preload.
        subroutine accumulate(pos,coeff,lo,hi)
            integer, intent(in) :: pos(:),lo,hi
            real(real64), intent(in) :: coeff(:)
            integer :: p
            integer(int64) :: i
            real(real64) :: term,element
            logical :: is_diag
            do i=lo,hi
                p=pos(i)
                if (.not.resident) then
                    if (p<prior_pos) call fail_file_io("Window scan",0,"Decreasing group position",block)
                    if (index<=angular_input%current%channel_offsets(2)) then
                        if (sparse_is_diagonal_position(angular_input%current,int(base+p,int64))) &
                            call fail_file_io("Window scan",0,"Diagonal T entry",block)
                    end if
                    prior_pos=p
                end if
                if (assembly) then
                    matrix(base+p)=matrix(base+p)+scale*coeff(i)
                else
                    if (direct) then
                        call lookup%lookup(base+p,element,is_diag)
                    else
                        element=density(p)
                        is_diag=diagonal(p)
                    end if
                    term=element*coeff(i)
                    if (.not.is_diag) term=term+term
                    acc=acc+term
                    if (track) abs_acc=abs_acc+abs(term)
                end if
            end do
        end subroutine
    end subroutine

    ! Advance through local columns even when a window begins in the middle
    ! of a column or a previous window was skipped by the orbital mask.
    subroutine fill_slice(block,base,n,local,eol,phase,density,diagonal)
        integer, intent(in) :: block,base,n,phase(2)
        integer, intent(inout) :: local
        logical, intent(in) :: eol
        real(real64), intent(out) :: density(:)
        logical, intent(out) :: diagonal(:)
        integer :: i,row,column,ib
        logical :: mode
        ib=block
        mode=eol
        associate(b=>angular_input%current,h=>angular_input%file%header)
            do i=1,n
                do while (base+i>b%column_ends(local+1))
                    local=local+1
                end do
                column=h%rank+1+(local-1)*h%rank_count
                row=b%row_indices(base+i)
                diagonal(i)=row==column
                density(i)=csf_density_matrix_element(mode,row,column,ib)
                if (phase(1)>0) density(i)=density(i)*density_phase(phase,block,row,column)
            end do
        end associate
    end subroutine
end module angular_window_operations
