program f_index_probe
    ! Module dependencies
    use ls_jj_subshell_terms, only: ls_jj_me
    use ls_jj_coefficients_low_j, only: table => ls_jj_f_5
    use jj2lsj_f_ranges, only: indexes, prepare_direct => prepare_f_index
    use jj2lsj_f_index, only: prepare_f_index, find_f_record, f_index_bytes
    use jj2lsj_profile, only: profile_start, profile_open, profile_finish
    implicit none (type, external)

    ! Only the last field of each five-field key varies.
    type(ls_jj_me), parameter :: a = ls_jj_me(1,2,3,4,5,1,2,3,4,5,-1,2,3)
    type(ls_jj_me), parameter :: b = ls_jj_me(1,2,3,4,4,1,2,3,4,5,1,3,7)
    type(ls_jj_me), parameter :: c = ls_jj_me(1,2,3,4,5,1,2,3,4,6,1,5,8)
    type(ls_jj_me), parameter :: duplicate = ls_jj_me(1,2,3,4,5,1,2,3,4,5,2,7,9)
    integer, parameter :: range_bytes = 7*(storage_size(0)/8)

    ! Test case and expected directory state
    character(16) :: scenario
    integer :: bytes

    call get_command_argument(1,scenario)
    bytes = 0
    select case (scenario)
    case ("empty")
        allocate(table(0))
    case ("split")
        table = [a,b,c]
    case ("duplicate")
        table = [a,c,duplicate,b]
    case ("unsorted")
        table = [a,c,b]
        bytes = 2*range_bytes
    case default
        error stop "Unknown index scenario"
    end select

    call profile_start()
    call profile_open("index.csv")
    call check_records()
    if (indexes(5)%attempted) error stop "Linear lookup prepared a directory"
    call prepare_f_index(5)
    call prepare_f_index(5)
    ! Exercise the builder's own guard as well as the diagnostic wrapper.
    call prepare_direct(5)
    if (.not.indexes(5)%attempted) error stop "Missing preparation attempt"
    if (allocated(indexes(5)%ranges) .neqv. (bytes > 0)) error stop "Partial directory"
    if (f_index_bytes(5) /= bytes) error stop "Unexpected directory size"
    call check_records()
    call prepare_f_index(6)
    if (f_index_bytes(6) /= range_bytes) error stop "Failure affected another table"
    call profile_finish()
    print '(a)', "Index probe passed"
contains
    subroutine check_records()
        ! Local declarations
        type(ls_jj_me) :: found
        integer :: i, pos

        do i = 1,size(table)
            associate (r => table(i))
                call find_f_record(5,[1,2,3,4,r%ls_two_j],[1,2,3,4,r%upper_term_two_j],pos,found)
            end associate
            if (scenario == "duplicate" .and. i == 3) then
                if (pos /= 1) error stop "Did not return first matching record"
            else if (pos /= i) then
                error stop "Wrong original position"
            end if
            associate (r => table(pos))
                if (found%coefficient_prefactor /= r%coefficient_prefactor .or. &
                    found%ratio_numerator /= r%ratio_numerator .or. found%ratio_denominator /= r%ratio_denominator) &
                    error stop "Wrong record payload"
            end associate
        end do
        call find_f_record(5,[1,2,3,4,4],[1,2,3,4,6],pos,found)
        if (pos /= 0) error stop "Unexpected partner match"
        call find_f_record(5,[1,2,3,4,6],[1,2,3,4,5],pos,found)
        if (pos /= 0) error stop "Unexpected prefix match"
    end subroutine check_records
end program f_index_probe
