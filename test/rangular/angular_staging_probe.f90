! Exercise the actual per-channel stream reader and compact column builder
! with synthetic data. No angular kernels or radial solvers are used.
program angular_staging_probe
    use iso_fortran_env, only: int64, real64
    use angular_columns, only: sparse_columns, serial_fits
    use coefficient_staging, only: coefficient_channel, initialize_channels, seal_channels, load_sort_input
    implicit none (type, external)
    type(coefficient_channel) :: buffers(31:33)
    type(sparse_columns) :: structure
    character(32) :: scenario
    integer :: capacity, n, i, channel, unit, parent, input_ends(3), input_rows(6)
    integer, allocatable :: columns(:), positions(:), labels(:)
    real(real64), allocatable :: values(:)
    integer(int64) :: length, expected_batches
    logical :: exists

    call get_command_argument(1,scenario)
    read(*,*) capacity,n
    call initialize_channels(buffers,"fixture",0,2,capacity)
    do i = 1, n
        call buffers(31)%append(i,2*i,217,coefficient(i))
        if (i <= capacity) call buffers(33)%append(i,2*i,217,coefficient(i))
    end do
    call seal_channels(buffers)
    expected_batches = 0
    if (n > capacity) expected_batches = (n+capacity-1)/capacity
    if (buffers(31)%batches /= expected_batches .or. any(buffers(32:)%batches /= 0)) error stop "spill policy"
    unit = buffers(31)%unit
    select case (scenario)
    case ("header")
        write(unit,pos=1) "BAD"
    case ("length")
        write(unit,pos=37) capacity+1
    case ("sequence")
        write(unit,pos=29) 2_int64
    case ("footer")
        inquire(unit=unit,size=length)
        write(unit,pos=length-7) -1_int64
    case ("trailing")
        write(unit) "!"
    case ("short")
        endfile(unit)
        read(unit,pos=1) i
        endfile(unit)
    case ("state")
        call buffers(31)%append(1,1,1,0.0_real64)
    case ("count")
        n = n+1
    end select
    do channel = 31, 33
        if (channel == 31) then
            i = n
        else
            i = merge(0,min(n,capacity),channel == 32)
        end if
        call load_sort_input(channel,2,i,columns,positions,labels,values,buffers(channel))
        do i = 1, size(values)
            if (columns(i) /= i .or. positions(i) /= 2*i .or. labels(i) /= 217) error stop "fields"
            if (transfer(values(i),0_int64) /= transfer(coefficient(i),0_int64)) error stop "bits"
        end do
        inquire(file=buffers(channel)%path,exist=exists)
        if (exists) error stop "leaked scratch"
    end do

    if (.not. serial_fits(3,6) .or. serial_fits(3,5) .or. serial_fits(huge(0),huge(0))) error stop "MC2 limit"
    call structure%initialize(1,0,1,3,6)
    call structure%append(1,1,1)
    call structure%append(2,2,2)
    call structure%append(3,1,3)
    if (scenario == "row") call structure%append(3,1,4)
    if (scenario == "diagonal") call structure%finish(3)
    call structure%append(3,3,4)
    call structure%finish(4)
    if (any(structure%ends /= [1,2,4]) .or. any(structure%rows(:4) /= [1,2,1,3])) error stop "MC2 rows"

    open(newunit=parent,status="scratch",access="stream",form="unformatted")
    open(newunit=unit,status="scratch",access="stream",form="unformatted")
    write(parent) 2,4,1,2,3,4
    if (scenario == "prefix") write(parent,pos=17) 0
    ! Rank 1 owns columns 2,4,6. The first two are retained.
    call structure%initialize(2,1,2,6,capacity,unit,1_int64)
    call structure%restore_prefix(parent,1_int64,2_int64,4_int64)
    call structure%append(6,2,5)
    call structure%append(6,6,6)
    call structure%finish(6)
    write(unit,pos=1) structure%ends
    read(unit,pos=1) input_ends,input_rows
    if (any(input_ends /= [2,4,6]) .or. any(input_rows /= [1,2,3,4,2,6])) error stop "indexed layout"
    call structure%initialize(3,3,4,1,capacity,unit,1_int64)
    call structure%finish(0)
    close(parent)
    close(unit)
    print *, "verified"
contains
    real(real64) function coefficient(index)
        integer, intent(in) :: index
        coefficient = merge(-0.0_real64,real(index,real64),mod(index,2)==0)
    end function
end program angular_staging_probe
