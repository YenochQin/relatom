program biorthogonal_sort
    use iso_fortran_env, only: real64, int64
    use grasp_parameters, only: orbital_index_radix
    use biorthogonal_subshell_layout, only: kappa_coefficient_units, biorthogonal_angular_unit
    use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
    use mcp_coefficient_storage, only: read_transfer_group, release_transfer_group, mcp_integral_count, &
        mcp_coefficient_count, mcp_packed_orbital_pairs, mcp_coefficient_end_offsets, mcp_bra_csf_indices, &
        mcp_ket_csf_indices, mcp_coefficient_values
    implicit none (type, external)

    integer, parameter :: low = orbital_index_radix+2, high = 2*orbital_index_radix+1
    integer, parameter :: labels(*) = [high,low,low,high,low,high,high]
    integer, parameter :: expected(*) = [2,3,5,1,4,6,7]
    real(real64), parameter :: weights(*) = [-0.0_real64, 2.0_real64**53, 1.0_real64, -1.25_real64, &
        -2.0_real64**53, 1.25_real64, nearest(1.0_real64,2.0_real64)]
    integer :: i, index, label
    character(16) :: mode

    call get_command_argument(1,mode)
    open(newunit=biorthogonal_angular_unit,status="scratch",access="stream",form="unformatted")
    open(newunit=kappa_coefficient_units(2),status="scratch",access="stream",form="unformatted")
    select case(mode)
    case("zero","limit")
        label = merge(0,orbital_index_radix**2,mode=="zero")
        write(kappa_coefficient_units(2)) 1,2,label,1.0_real64
        call sort_biorthogonal_mcp([0,1],1)
        error stop "Invalid label was accepted"
    case("budget")
        ! 50,000 records require more than the test's 1 MiB cap before reading.
        call sort_biorthogonal_mcp([0,50000],1)
        error stop "Budget was ignored"
    end select

    do i = 1,size(labels)
        write(kappa_coefficient_units(2)) i,100-i,labels(i),weights(i)
    end do
    open(newunit=kappa_coefficient_units(3),status="scratch",access="stream",form="unformatted")
    write(kappa_coefficient_units(3)) 10,11,low,-1.0_real64
    call sort_biorthogonal_mcp([0,size(labels),1],1)
    rewind(biorthogonal_angular_unit)
    call read_transfer_group(biorthogonal_angular_unit)
    if (mcp_integral_count /= 0 .or. mcp_coefficient_count /= 0) error stop "Missing empty group"
    call release_transfer_group()
    call read_transfer_group(biorthogonal_angular_unit)
    if (mcp_integral_count /= 2 .or. mcp_coefficient_count /= size(labels)) error stop "Incorrect group counts"
    if (any(mcp_packed_orbital_pairs /= [low,high])) error stop "Incorrect key order"
    if (any(mcp_coefficient_end_offsets /= [3,7])) error stop "Incorrect inclusive ends"
    do i = 1,size(expected)
        index = expected(i)
        if (mcp_bra_csf_indices(i) /= index .or. mcp_ket_csf_indices(i) /= 100-index) error stop "Unstable scatter"
        if (transfer(mcp_coefficient_values(i),0_int64) /= transfer(weights(index),0_int64)) error stop "Weight bits changed"
    end do
    call release_transfer_group()
    call read_transfer_group(biorthogonal_angular_unit)
    if (mcp_integral_count /= 1 .or. mcp_coefficient_count /= 1) error stop "Incorrect singleton counts"
    if (mcp_packed_orbital_pairs(1) /= low .or. mcp_coefficient_end_offsets(1) /= 1) error stop "Incorrect singleton"
    call release_transfer_group()
    close(kappa_coefficient_units(2))
    close(kappa_coefficient_units(3))
    close(biorthogonal_angular_unit)
end program
