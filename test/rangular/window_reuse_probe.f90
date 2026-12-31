! Drive the production writer with two positions per window. No atomic kernels.
program window_reuse_probe
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use iso_fortran_env, only: int64,real64
    use grasp_parameters, only: radix=>orbital_index_radix
    use angular_output, only: angular_writer
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use rangular_profile, only: open_stage_profile,close_stage_profile
    implicit none (type,external)
    integer, parameter :: label=(radix+1)*(radix*radix+1)
    type(angular_writer) :: writer
    type(window_builder) :: tiles
    type(sparse_columns) :: columns
    character(32) :: mode,argument
    integer(int64) :: grant
    integer :: n,p,i,keys(4)

    call install_config("spin-angular","window_power"//nul//"1"//nul)
    call get_command_argument(1,mode)
    call get_command_argument(2,argument)
    read(argument,*) grant
    select case(mode)
    case('repeat')
        n=24
    case('exact')
        n=6
    case('grow','boundary')
        n=4
    case default
        error stop "unknown window scenario"
    end select
    call open_stage_profile("timings.csv")
    call writer%open("case.spin-angular",0,1,1_int64,0,1,2,8,[n],0,repeat("a",64))
    if (mode=='grow'.or.mode=='boundary') writer%header%segment_capacity=1
    call writer%begin_block(1,n,1,0)
    call tiles%start(writer%header,writer%current,1,grant,columns,writer%stream)
    if (tiles%width/=2) error stop "expected window power one"
    ! A tail-sized buffer and one discovery slot reproduce the byte boundary
    ! reported in evidence 0132 during 26338 -> 39507 input growth.
    if (mode=='boundary') call tiles%grow_input(26338,0_int64)
    do p=1,n
        call columns%append(p,p,p)
        if (mod(p,2)==1) then
            if (mode=='grow'.or.mode=='boundary') then
                ! One extra record in window two forces another input allocation.
                do i=1,merge(26338,64,mode=='boundary')+p/2
                    call tiles%append(columns,p,p,p,33,label,real(i,real64))
                end do
            else
                select case(p)
                case(1,3)
                    keys=[6,4,8,2]
                case(5)
                    keys=[2,3,6,8]
                case default
                    keys=[3,1,2,6]
                end select
                do i=1,4
                    call tiles%append(columns,p,p,p,33,keys(i)*label,real(i,real64))
                end do
            end if
        else
            call tiles%flush(writer%header,writer%current,columns,writer%stream,writer%staging_path)
            if (mode=='repeat'.and.p>=8) then
                if (tiles%unique/=6) error stop "wrong key count"
                if (any(tiles%slots(:6)/=[6,1,5,2,3,4])) error stop "changed discovery slots"
                if (any(tiles%keys(2:6)<=tiles%keys(:5))) error stop "unsorted dictionary"
            end if
        end if
    end do
    call columns%finish(n)
    call tiles%finish(writer,columns)
    call columns%release()
    call writer%close_block()
    call writer%prepare_completion()
    call writer%finish()
    call writer%publish()
    call close_stage_profile()
end program
