program pointer_defaults
    use, intrinsic :: iso_fortran_env, only: int64
    use jj2lsj_conversion, only: cs_function_ls, csf_basis_ls, as_function_ls, asf_basis_ls, lsj_list, &
        allocate_ls_vectors, release_ls_expansion
    implicit none (type, external)
    type(csf_basis_ls) :: basis
    type(as_function_ls) :: state
    type(asf_basis_ls) :: states
    type(lsj_list) :: list
    type(cs_function_ls), allocatable :: rows(:)
    integer :: i
    if (associated(basis%shell).or.associated(basis%csf).or.associated(basis%parent)) error stop "basis defaults"
    if (associated(state%eigenvector).or.associated(states%asf).or.associated(list%items)) error stop "ASF defaults"
    call check_selection([1001, 2], 1000)
    call check_selection([999], 1)
    call check_selection([1, 1000, 999], 1001)
    call check_selection([integer ::], 0)

    ! A partially constructed expansion must not rely on the global root count
    ! or the number of selected levels to identify the slots that need release.
    allocate(states%asf(17:19), states%csf_set_ls%csf(4:5))
    allocate(states%asf(19)%eigenvector(3), states%csf_set_ls%csf(5)%occupation(1))
    call release_ls_expansion(states)
    if (associated(states%asf) .or. associated(states%csf_set_ls%csf)) error stop "Partial release"
    call release_ls_expansion(states)
    do i=1,2
        allocate(rows(2))
        call check_row(rows(1))
        call check_row(rows(2))
        allocate(rows(1)%occupation(3))
        rows(1)%occupation=2
        if (any(rows(1)%occupation/=2)) error stop "pointer allocation"
        deallocate(rows(1)%occupation)
        if (associated(rows(1)%occupation)) error stop "pointer deallocation"
        deallocate(rows)
    end do
contains
    subroutine check_selection(selected, row_count)
        integer, intent(in) :: selected(:), row_count
        integer :: level, row

        states%csf_set_ls%ls_csf_count = row_count
        call allocate_ls_vectors(states, 1001, selected)
        if (size(states%asf) /= 1001 .or. states%asf_count /= size(selected)) error stop "Wrong ASF counts"
        do level = 1, size(states%asf)
            if (associated(states%asf(level)%eigenvector) .neqv. any(selected == level)) error stop "Selection"
            if (.not.associated(states%asf(level)%eigenvector)) cycle
            if (size(states%asf(level)%eigenvector) /= row_count) error stop "Wrong LS vector length"
            do row = 1, row_count
                if (transfer(states%asf(level)%eigenvector(row),0_int64) /= 0_int64) error stop "Nonzero LS tail"
            end do
            states%asf(level)%eigenvector = -1
        end do
        call release_ls_expansion(states)
        if (associated(states%asf) .or. states%asf_count /= 0) error stop "LS vector release"
    end subroutine check_selection

    subroutine check_row(row)
        type(cs_function_ls), intent(in) :: row
        if (associated(row%occupation).or.associated(row%seniority).or.associated(row%w).or. &
            associated(row%shell_two_l).or.associated(row%shell_two_s).or.associated(row%intermediate_two_l).or. &
            associated(row%intermediate_two_s)) error stop "CSF component defaults"
    end subroutine check_row
end program pointer_defaults
