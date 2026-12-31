! Cross the real 21-bit boundary without a reduced test-only format.
! The parent has two full windows and one open tail. The child inserts
! an orbital before all old orbitals and a smaller key into that tail.
program windowed_boundary_probe
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use iso_fortran_env, only: int64,real64
    use grasp_parameters, only: radix=>orbital_index_radix
    use angular_output, only: angular_writer,angular_parent
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use angular_window_prefix, only: import_window_prefix
    use angular_window_storage, only: slot_limit
    use angular_solver_input, only: angular_input
    use angular_window_operations, only: window_result,evaluate_windows
    use scf_iteration_state, only: level_average_weights
    implicit none (type,external)
    integer, parameter :: orbitals=64,base=(radix+1)*(radix*radix+1)
    integer(int64), parameter :: grant=384_int64*1024*1024
    real(real64), parameter :: big=2.0_real64**55
    character(32) :: mode

    call install_config("spin-angular","window_power"//nul//"1"//nul)
    call get_command_argument(1,mode)
    select case(trim(mode))
    case("write")
        call generate("parent.bin",5,.false.,grant)
        call generate("full.bin",7,.false.,grant)
    case("reuse")
        call generate("reused.bin",7,.true.,grant)
    case("budget")
        call generate("reused.bin",7,.true.,1048576_int64)
    case("read")
        call contract()
    case default
        error stop "Expected write, reuse, budget or read"
    end select
contains
    subroutine generate(path,count,reuse,budget)
        character(*), intent(in) :: path
        integer, intent(in) :: count
        logical, intent(in) :: reuse
        integer(int64), intent(in) :: budget
        type(angular_writer) :: writer
        type(angular_parent) :: parent
        type(sparse_columns) :: columns
        type(window_builder) :: tiles
        integer :: i,p,shift,first,last,boundary

        shift=merge(0,1,count==5)
        first=(1+shift)*base
        last=(orbitals+shift)*base
        call writer%open(path,0,1,2_int64,0,1,2,orbitals+shift,[count],0,repeat("a",64))
        writer%header%segment_capacity=1024
        call writer%begin_block(1,count,1,0)
        call tiles%start(writer%header,writer%current,1,budget,columns,writer%stream)
        if (tiles%width/=2 .or. slot_limit/=2097151) error stop "Unexpected fixture layout"
        if (reuse) then
            call parent%dataset%open("parent.bin",0,1,1)
            parent%block=1
            parent%orbitals=[(i+1,i=1,orbitals)]
            call import_window_prefix(tiles,writer,parent,columns)
            call parent%dataset%close()
            if (tiles%base/=4 .or. columns%pending/=1 .or. tiles%used/=1 .or. &
                tiles%unique/=slot_limit+1 .or. tiles%retained/=slot_limit+2051_int64) &
                error stop "Wrong retained prefix"
        end if
        boundary=0
        do p=columns%completed+1,count
            call columns%append(p,p,p)
            select case(p)
            case(1)
                call fill_compact(tiles,columns,shift,boundary)
            case(3)
                call tiles%append(columns,p,p,p,33,first,-big)
                do i=1,2048
                    call tiles%append(columns,p,p,p,33,boundary,1.0_real64)
                end do
                call tiles%append(columns,p,p,p,33,first,1.0_real64)
            case(5)
                call tiles%append(columns,p,p,p,33,last,3.0_real64)
            case(6)
                call tiles%append(columns,p,p,p,33,last,2.0_real64)
                call tiles%append(columns,p,p,p,33,base,-3.0_real64)
            end select
            if (columns%pending==tiles%width) &
                call tiles%flush(writer%header,writer%current,columns,writer%stream,writer%staging_path)
        end do
        call columns%finish(count)
        call tiles%finish(writer,columns)
        call writer%close_block()
        call writer%prepare_completion()
        call writer%finish()
        call writer%publish()
    end subroutine

    subroutine fill_compact(tiles,columns,shift,boundary)
        type(window_builder), intent(inout) :: tiles
        type(sparse_columns), intent(in) :: columns
        integer, intent(in) :: shift
        integer, intent(out) :: boundary
        integer :: pair(orbitals*(orbitals+1)/2),i,j,n
        n=0
        do i=1,orbitals
            do j=i,orbitals
                n=n+1
                pair(n)=(i+shift)*radix+j+shift
            end do
        end do
        n=0
        do i=1,size(pair)
            do j=i,size(pair)
                boundary=pair(i)*radix*radix+pair(j)
                if (n==slot_limit) return
                n=n+1
                call tiles%append(columns,1,1,1,33,boundary,merge(big,1.0_real64,n==1))
            end do
        end do
        error stop "Insufficient distinct keys"
    end subroutine

    subroutine contract()
        type(window_result) :: sums
        logical :: required(orbitals+1)
        allocate(level_average_weights(7))
        level_average_weights=1
        call angular_input%open("reused.bin",0,1,1)
        call angular_input%select_block(1)
        required=.true.
        call evaluate_windows(1,sums,no_clock,37,required=required,absolute=.true.)
        if (size(sums%values)/=slot_limit+3 .or. sums%contributions/=slot_limit+2053_int64) &
            error stop "Incomplete mixed-width contraction"
        if (transfer(sums%values(1),0_int64)/=transfer(-3.0_real64,0_int64) .or. &
            transfer(sums%values(2),0_int64)/=transfer(1.0_real64,0_int64) .or. &
            transfer(sums%absolute(2),0_int64)/=transfer(2*big,0_int64) .or. &
            transfer(sums%values(slot_limit+2),0_int64)/=transfer(2048.0_real64,0_int64) .or. &
            transfer(sums%values(slot_limit+3),0_int64)/=transfer(5.0_real64,0_int64)) &
            error stop "Wrong mixed-width sums"
        required=.false.
        required(1)=.true.
        call evaluate_windows(1,sums,no_clock,1,required=required)
        if (count(sums%selected)/=1 .or. sums%contributions/=1 .or. sums%skipped_bytes<=0 .or. &
            transfer(sums%values(1),0_int64)/=transfer(-3.0_real64,0_int64)) error stop "Wide group selection lost"
        call angular_input%close()
        deallocate(level_average_weights)
    end subroutine

    real(real64) function no_clock()
        no_clock=0
    end function
end program windowed_boundary_probe
