! Compare every large f-shell record with an independent first-match linear scan.
program test_f_index
    use iso_fortran_env, only: real64, int64
    use ls_jj_subshell_terms, only: ls_jj_me
    use ls_jj_coefficients_low_j, only: ls_jj_f_5
    use ls_jj_coefficients_f6, only: ls_jj_f_6
    use ls_jj_coefficients_f7, only: ls_jj_f_7
    use jj2lsj_conversion, only: ls_jj_recoupling_coefficient
    use jj2lsj_f_index, only: prepare_f_index, find_f_record, f_index_bytes
    use jj2lsj_f_ranges, only: indexes, prepare_direct => prepare_f_index
    use jj2lsj_profile, only: profile_start, profile_open, profile_finish
    use iso_c_binding, only: c_size_t, c_int
    implicit none (type, external)

#ifdef JJ2LSJ_WRAP_MALLOC
    ! Test-only allocation interceptor
    interface
        subroutine arm_index_failure(bytes) bind(c)
            import c_size_t
            integer(c_size_t), value :: bytes
        end subroutine
        integer(c_int) function disarm_index_failure() bind(c)
            import c_int
        end function
    end interface
#endif

    ! Optional failure run, one occupation per process
    integer :: failed_table
    character(1) :: argument

    failed_table = 0
    if (command_argument_count() > 0) then
        call get_command_argument(1,argument)
        read(argument,*) failed_table
        if (failed_table < 5 .or. failed_table > 7) error stop "Unexpected occupation"
        call profile_start()
        call profile_open("index.csv")
    end if
    call check_table(5,ls_jj_f_5,198)
    call check_table(6,ls_jj_f_6,295)
    call check_table(7,ls_jj_f_7,327)
    if (failed_table /= 0) call profile_finish()
contains
    subroutine check_table(n, table, ranges)
        integer, intent(in) :: n, ranges
        type(ls_jj_me), intent(in) :: table(:)
        type(ls_jj_me) :: found
        integer :: i, pos, reference, key(5), jj(5), previous(5), misses, bytes
        real(real64) :: expected

        if (f_index_bytes(n) /= 0) error stop "Index prepared too early"
        previous = -1
        misses = 0
        do i = 1,size(table)
            associate (r => table(i))
                key = [r%ls_term_index,r%ls_two_quasispin,r%ls_two_l,r%ls_two_s,r%ls_two_j]
                jj = [r%lower_j_occupation,r%lower_two_quasispin,r%lower_term_two_j,r%upper_two_quasispin,r%upper_term_two_j]
            end associate
            if (i == 1) then
                ! Before serial preparation the lookup must be read-only and linear.
                call find_f_record(n,key,jj,pos,found)
                if (pos /= 1 .or. f_index_bytes(n) /= 0) error stop "Wrong unprepared lookup"
                bytes = ranges*7*(storage_size(0)/8)
#ifdef JJ2LSJ_WRAP_MALLOC
                if (n == failed_table) call arm_index_failure(int(bytes,c_size_t))
#endif
                call prepare_f_index(n)
                call prepare_f_index(n)
                if (n == failed_table) then
                    call prepare_direct(n)
#ifdef JJ2LSJ_WRAP_MALLOC
                    if (disarm_index_failure() /= 1) error stop "Expected one directory allocation"
#endif
                    if (.not.indexes(n)%attempted .or. allocated(indexes(n)%ranges)) error stop "Invalid failed index"
                    bytes = 0
                end if
                if (f_index_bytes(n) /= bytes) error stop "Wrong f index size"
            end if
            reference = linear(table,key,jj)
            call find_f_record(n,key,jj,pos,found)
            if (reference /= i .or. pos /= reference) error stop "Changed f record number"
            associate (r => table(reference))
                if (r%coefficient_prefactor /= found%coefficient_prefactor .or. &
                    r%ratio_numerator /= found%ratio_numerator .or. r%ratio_denominator /= found%ratio_denominator) &
                    error stop "Changed f record payload"
                if (n == 7) then
                    expected = 1.0_real64*r%coefficient_prefactor*sqrt(1.0_real64*r%ratio_numerator)/ &
                        sqrt(1.0_real64*r%ratio_denominator)
                else
                    expected = r%coefficient_prefactor*sqrt(1.0_real64*r%ratio_numerator/r%ratio_denominator)
                end if
            end associate
            call check_value(n,key,jj,expected)
            if (any(key /= previous)) then
                call check_miss(n,table,[-1,key(2:)],jj)
                call check_miss(n,table,key,[jj(:4),-1])
                misses = misses+2
                previous = key
            end if
        end do
        if (misses /= 2*ranges) error stop "Unexpected f prefix runs"
        write(*,"(a,i0,a,i0,a,i0)") "f",n," records ",size(table),", missing keys ",misses
    end subroutine check_table

    pure integer function linear(table, key, jj) result(position)
        type(ls_jj_me), intent(in) :: table(:)
        integer, intent(in) :: key(5), jj(5)
        integer :: i

        position = 0
        do i = 1,size(table)
            associate (r => table(i))
                if (key(1) /= r%ls_term_index .or. key(2) /= r%ls_two_quasispin .or. key(3) /= r%ls_two_l .or. &
                    key(4) /= r%ls_two_s .or. key(5) /= r%ls_two_j) cycle
                if (jj(1) /= r%lower_j_occupation .or. jj(2) /= r%lower_two_quasispin .or. jj(3) /= r%lower_term_two_j .or. &
                    jj(4) /= r%upper_two_quasispin .or. jj(5) /= r%upper_term_two_j) cycle
                position = i
                return
            end associate
        end do
    end function linear

    subroutine check_miss(n,table,key,jj)
        integer, intent(in) :: n, key(5), jj(5)
        type(ls_jj_me), intent(in) :: table(:)
        type(ls_jj_me) :: found
        integer :: pos

        call find_f_record(n,key,jj,pos,found)
        if (pos /= 0 .or. linear(table,key,jj) /= 0) error stop "Unexpected f record"
        call check_value(n,key,jj,0.0_real64)
    end subroutine check_miss

    subroutine check_value(n,key,jj,expected)
        integer, intent(in) :: n, key(5), jj(5)
        real(real64), intent(in) :: expected
        real(real64) :: value, hole

        value = ls_jj_recoupling_coefficient(3,n,key(1),key(2),key(3),key(4),key(5),5,jj(1),jj(2),jj(3),7,jj(4),jj(5))
        if (transfer(value,0_int64) /= transfer(expected,0_int64)) error stop "Changed f coefficient bits"
        if (n == 7) return
        hole = expected
        if (mod(jj(2)+jj(4)-key(2),4) /= 0) hole = -hole
        value = ls_jj_recoupling_coefficient(3,14-n,key(1),key(2),key(3),key(4),key(5),5,6-jj(1),jj(2),jj(3),7,jj(4),jj(5))
        if (transfer(value,0_int64) /= transfer(hole,0_int64)) error stop "Changed f hole coefficient bits"
    end subroutine check_value
end program test_f_index
