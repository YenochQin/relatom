! Decode the actual block stream against an independent ascending-key scan.
program transition_sort
    use iso_fortran_env, only: int64, real64
    use binary_stream_writer, only: stream_writer, require_stream
    use grasp_parameters, only: radix => orbital_index_radix
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa
    use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count, initial_orbital_principal_n, &
        final_orbital_principal_n, initial_orbital_kappa, final_orbital_kappa
    use radial_grid_state, only: radial_point_count
    use radial_wavefunctions, only: allocate_radial_orbital_set, initial_radial_orbitals, final_radial_orbitals
    use map_merged_orbitals_interface, only: map_merged_orbitals
    use sort_transition_angular_coefficients_interface, only: sort_transition_angular_coefficients
    use transition_matrix_workspace, only: requested_multipole_count
    implicit none (type, external)

    integer :: i, j, status, keys(81)
    character(16) :: mode

    ! Initial lacks merged orbital 1, final lacks orbital 10.
    orbital_count = 10
    orbital_principal_n(:10) = [(i,i=1,10)]
    orbital_kappa(:10) = -1
    initial_orbital_count = 9
    final_orbital_count = 9
    initial_orbital_principal_n(:9) = orbital_principal_n(2:10)
    final_orbital_principal_n(:9) = orbital_principal_n(:9)
    initial_orbital_kappa(:9) = -1
    final_orbital_kappa(:9) = -1
    call map_merged_orbitals
    radial_point_count = 8
    call allocate_radial_orbital_set(initial_radial_orbitals,9,status)
    if (status /= 0) error stop "initial orbital allocation"
    call allocate_radial_orbital_set(final_radial_orbitals,9,status)
    if (status /= 0) error stop "final orbital allocation"
    initial_radial_orbitals%last_grid_index = 8
    final_radial_orbitals%last_grid_index = 8
    requested_multipole_count = 2
    keys = [((i*radix+j,j=1,9),i=2,10)]
    call get_command_argument(1,mode)
    select case (mode)
    case ("label")
        call check([2*radix])
    case ("initial")
        call check([radix+1])
    case ("final")
        call check([2*radix+10])
    case ("endpoint")
        final_radial_orbitals%last_grid_index(1) = 0
        call check([keys(1)])
    case ("")
        call check([integer ::])
        call check([0,0,0])
        call check([(keys(1),i=1,133)])
        call check(keys)
        call check(keys(81:1:-1))
        call check([0,keys(81),keys(2),keys(1),0,keys(2),keys(81),keys(1),keys(2)])
        call check([keys(1),0,keys(2),keys(3),keys(2),keys(1)],3)
        stop
    end select
    error stop "expected rejection"
contains
    subroutine check(labels,terms_per_pair)
        integer, intent(in) :: labels(:)
        integer, optional, intent(in) :: terms_per_pair
        type(stream_writer) :: output
        integer :: unit, sorted, j, k, stride, head(4), groups, label, length, bra, ket
        integer :: rows(2,size(labels))
        integer(int64) :: skipped, bytes, pos
        real(real64), parameter :: pattern(5) = [1.e20_real64, -0.0_real64, 1.0_real64, -1.e20_real64, 0.0_real64]
        real(real64) :: values(size(labels)), value

        stride = 1
        if (present(terms_per_pair)) stride = terms_per_pair
        open(newunit=unit,status="scratch",access="stream",form="unformatted")
        do j=1,size(labels),stride
            k = j+stride-1
            rows(1,j:k) = 1+(j-1)/4
            rows(2,j:k) = 1+mod(j-1,4)
            values(j:k) = [(pattern(1+mod(label-1,5)),label=j,k)]
            write(unit) rows(:,j),stride,labels(j:k),values(j:k)
        end do
        call output%open_scratch()
        call require_stream(output)
        call sort_transition_angular_coefficients(unit,output,.false.,2,3,zero_labels=skipped)
        close(unit)
        if (skipped /= count(labels==0,kind=int64)) error stop "zero label count"
        call output%release_unit(sorted)
        call require_stream(output)
        read(sorted,pos=1) head,groups
        if (any(head /= [2,3,10,2])) error stop "block header"
        do k=1,size(keys)
            if (.not.any(labels==keys(k))) cycle
            read(sorted) label,length
            if (label /= keys(k) .or. length /= count(labels==label)) error stop "group header"
            groups = groups-1
            do j=1,size(labels)
                if (labels(j) /= label) cycle
                read(sorted) bra,ket,value
                if (any([bra,ket] /= rows(:,j))) error stop "row order"
                if (transfer(value,0_int64) /= transfer(values(j),0_int64)) error stop "weight bits"
            end do
        end do
        inquire(unit=sorted,pos=pos,size=bytes)
        if (groups /= 0 .or. pos /= bytes+1) error stop "group count or trailing data"
        close(sorted)
    end subroutine check
end program transition_sort
