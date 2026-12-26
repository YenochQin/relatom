! Count ordered Breit quartets from pair multiplicities before any matrix output.
module breit_table_layout
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64
    use grasp_parameters, only: max_orbitals, maximum_orbital_two_j, orbital_index_radix
    implicit none (type, external)
    private
    public :: check_ci_integral_basis, breit_table_size
contains
    subroutine check_ci_integral_basis(abort_handler)
        use input_error_handling, only: abort_input, fail_input_io
        use orbital_csf_basis, only: orbital_count, orbital_l, orbital_two_j
        use hamiltonian_correction_flags, only: include_transverse_interaction
        use breit_integral_tables, only: release_breit_tables
        procedure(abort_input), optional :: abort_handler
        integer :: group, n
        integer(int64) :: entries
        character(160) :: message

        n = orbital_count
        if (n < 1 .or. n > max_orbitals .or. n >= orbital_index_radix) then
            write(message,'(a,i0,a,i0)') "CI orbital count ", n, " outside 1..", min(max_orbitals,orbital_index_radix-1)
            call fail_input_io(0,-1,message,abort_handler)
        end if
        if (any(orbital_two_j(:n) < 1) .or. any(orbital_two_j(:n) > maximum_orbital_two_j) .or. &
            any(mod(orbital_two_j(:n),2) == 0)) call fail_input_io(0,-1,"Invalid CI orbital 2j",abort_handler)
        if (any(orbital_l(:n) < 0) .or. any(orbital_l(:n) > (maximum_orbital_two_j-1)/2)) &
            call fail_input_io(0,-1,"Invalid CI orbital l",abort_handler)
        if (any(abs(2*orbital_l(:n)-orbital_two_j(:n)) /= 1)) &
            call fail_input_io(0,-1,"Inconsistent CI orbital l and 2j",abort_handler)
        call release_breit_tables()
        if (.not. include_transverse_interaction) return
        do group = 1, 2
            entries = breit_table_size(group,orbital_l(:n),orbital_two_j(:n))
            ! Every slice needs an exclusive end offset, including the last slice.
            if (entries >= huge(0)) then
                write(message,'(a,i0,a,i0,a,i0,a,i0)') "Breit group ",group," offset overflow: entries=",entries, &
                    ", orbitals=",n,", max 2j=",maxval(orbital_two_j(:n))
                call fail_input_io(0,-1,message,abort_handler)
            end if
        end do
    end subroutine check_ci_integral_basis

    pure integer(int64) function breit_table_size(group,l,two_j) result(entries)
        integer, intent(in) :: group,l(:),two_j(:)
        integer(int64) :: pairs(0:7)
        integer :: a,b,rank,k,mask,first,last,span

        if (group < 1 .or. group > 2 .or. size(l) /= size(two_j) .or. size(l) < 1 .or. size(l) > max_orbitals) &
            error stop "Invalid Breit table dimensions"
        entries = 0
        span = 2-group
        do rank = 1-span, maxval(two_j)+span
            ! Group 1 has three possible tensor ranks. Each pair sets one bit per
            ! allowed rank. A nonempty intersection counts the quartet exactly once.
            pairs = 0
            do a = 1,size(l)
                do b = 1,size(l)
                    if (mod(rank+l(a)+l(b),2) /= span) cycle
                    first = abs(two_j(a)-two_j(b))/2
                    last = (two_j(a)+two_j(b))/2
                    mask = 0
                    do k = rank-span,rank+span
                        if (first <= k .and. k <= last) mask = ibset(mask,k-rank+span)
                    end do
                    pairs(mask) = pairs(mask)+1
                end do
            end do
            do a = 1,7
                do b = 1,7
                    if (iand(a,b) /= 0) entries = entries+pairs(a)*pairs(b)
                end do
            end do
        end do
    end function breit_table_size
end module breit_table_layout
