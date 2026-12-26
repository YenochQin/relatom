program biorthogonal_sort
    use binary_stream_writer, only: stream_writer, require_stream
    use iso_fortran_env, only: real64, int64
    use grasp_parameters, only: orbital_index_radix
    use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
    use biorthogonal_staging, only: begin_staging, append_transfer, drain_staging
    use biorthogonal_subshell_mapping, only: active_orbital_positions_by_group
    use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
    use mcp_coefficient_storage, only: read_transfer_group, release_transfer_group, mcp_integral_count, &
        mcp_coefficient_count, apply_subshell_transfer
    implicit none (type, external)

    integer, parameter :: low = orbital_index_radix+2, high = 2*orbital_index_radix+1
    integer, parameter :: labels(*) = [high,low,low,high,low,high,high]
    integer, parameter :: expected(*) = [2,3,5,1,4,6,7]
    real(real64), parameter :: weights(*) = [-0.0_real64, 2.0_real64**53, 1.0_real64, -1.25_real64, &
        -2.0_real64**53, 1.25_real64, nearest(1.0_real64,2.0_real64)]
    integer :: i, index, label, directory(2), bra(7), ket(7)
    integer(int64) :: offsets(3), pairs, records, positions(3)
    type(stream_writer) :: sink
    real(real64) :: values(7), input(100,2), output(100,2)
    character(16) :: mode

    call get_command_argument(1,mode)
    open(newunit=biorthogonal_angular_unit,status="scratch",access="stream",form="unformatted")
    call sink%attach(biorthogonal_angular_unit)
    call begin_staging(3)
    select case(mode)
    case("zero","limit")
        label = merge(0,orbital_index_radix**2,mode=="zero")
        call append_transfer(2,1,2,label,1.0_real64)
        call sort_biorthogonal_mcp([integer(int64) :: 0,1],1,sink,positions)
        error stop "Invalid label was accepted"
    case("budget")
        ! 50,000 records require more than the test's 1 MiB cap before reading.
        call sort_biorthogonal_mcp([integer(int64) :: 0,50000],1,sink,positions)
        error stop "Budget was ignored"
    end select

    do i = 1,size(labels)
        call append_transfer(2,i,100-i,labels(i),weights(i))
    end do
    call append_transfer(3,10,11,low,-1.0_real64)
    call sort_biorthogonal_mcp([integer(int64) :: 0,size(labels),1],1,sink,positions)
    call sink%release_unit()
    call require_stream(sink)
    rewind(biorthogonal_angular_unit)
    read(biorthogonal_angular_unit) pairs, records, offsets(1)
    if (any([pairs,records,offsets(1)] /= 0)) error stop "Missing empty group"
    read(biorthogonal_angular_unit) pairs, records, directory, offsets, bra, ket, values
    if (pairs /= 2 .or. records /= size(labels)) error stop "Incorrect group counts"
    if (any(directory /= [low,high])) error stop "Incorrect key order"
    if (any(offsets /= [0,3,7])) error stop "Incorrect intervals"
    do i = 1,size(expected)
        index = expected(i)
        if (bra(i) /= index .or. ket(i) /= 100-index) error stop "Unstable scatter"
        if (transfer(values(i),0_int64) /= transfer(weights(index),0_int64)) error stop "Weight bits changed"
    end do
    rewind(biorthogonal_angular_unit)
    active_orbital_positions_by_group(2,:2) = [1,2]
    active_orbital_positions_by_group(3,:2) = [1,2]
    call read_transfer_group(biorthogonal_angular_unit,1)
    if (mcp_integral_count /= 0 .or. mcp_coefficient_count /= 0) error stop "Empty group"
    call release_transfer_group()
    call read_transfer_group(biorthogonal_angular_unit,2)
    input = 1.0_real64
    do i = 1,2
        call apply_subshell_transfer(input,2,[2.0_real64,1.0_real64],output)
        if (any(output(:,1) /= output(:,2))) error stop "Root mismatch"
        if (any(output([2,3,5],1) /= 2*weights([2,3,5]))) error stop "Transfer window"
        if (count(output(:,1)/=0) /= 3) error stop "Wrong target"
    end do
    call release_transfer_group()
    call read_transfer_group(biorthogonal_angular_unit,3)
    if (mcp_integral_count /= 1 .or. mcp_coefficient_count /= 1) error stop "Incorrect singleton counts"
    call release_transfer_group()
    ! Interleave two source orbitals for the same target. Reversing the pair list
    ! or grouping the sum differently loses the unit term after cancellation.
    rewind(biorthogonal_angular_unit)
    call sink%attach(biorthogonal_angular_unit)
    call begin_staging(1)
    call append_transfer(1,1,4,2*orbital_index_radix+3,1.0_real64)
    call append_transfer(1,1,2,orbital_index_radix+3,2.0_real64**53)
    call append_transfer(1,1,3,orbital_index_radix+3,-2.0_real64**53)
    call drain_staging()
    call sort_biorthogonal_mcp([integer(int64) :: 3],1,sink,positions)
    call sink%release_unit()
    call require_stream(sink)
    rewind(biorthogonal_angular_unit)
    active_orbital_positions_by_group(1,:3) = [1,2,3]
    call read_transfer_group(biorthogonal_angular_unit,1)
    call apply_subshell_transfer(input,3,[1.0_real64,1.0_real64,1.0_real64],output)
    if (any(output(1,:) /= 1.0_real64)) error stop "Target pair order changed"
    call release_transfer_group()
    close(biorthogonal_angular_unit)
end program
