! One ordered list for input, selection, angular generation and reporting.
module transition_multipoles
    use input_error_handling, only: abort_input, read_input_record, flush_answer_prompt, fail_input_answer
    implicit none (type, external)
    private
    public :: multipole, requests, max_requests, read_requests, parse_requests, set_requests

    integer, parameter :: max_requests = 2*9
    type :: multipole
        integer :: rank, parity, code
        logical :: electric, different_j
        character(2) :: name
    end type
    type(multipole), allocatable, protected :: requests(:)
contains
    ! No options are prompted until every token, including the last one, is valid.
    subroutine parse_requests(record, codes, n)
        character(*), intent(in) :: record
        integer, intent(out) :: codes(max_requests), n
        integer :: first, last, rank, code, used

        n = 0
        used = 0
        codes = 0
        first = 1
        do while (first <= len(record))
            if (index(" ,;",record(first:first)) /= 0) then
                first = first + 1
                cycle
            end if
            last = scan(record(first:)," ,;")
            if (last == 0) last = len(record)-first+2
            if (last /= 3) return
            if (index("EM",record(first:first)) == 0) return
            rank = index("123456789",record(first+1:first+1))
            if (rank == 0) return
            code = rank*(-1)**rank
            if (record(first:first) == "M") code = -code
            if (.not.any(codes(:used) == code)) then
                used = used + 1
                codes(used) = code
            end if
            first = first + 3
        end do
        n = used
    end subroutine parse_requests

    subroutine read_requests(codes, restrictions, n, abort_handler)
        use iso_fortran_env, only: input_unit, output_unit, error_unit
        use yes_no_input, only: read_yes_no
        integer, intent(out) :: codes(max_requests), restrictions(max_requests), n
        procedure(abort_input), optional :: abort_handler
        character(:), allocatable :: record
        character(256) :: message
        integer :: status, i

        do
            write(output_unit,*) "Enter the list of transition specifications"
            write(output_unit,*) " e.g.,  E1,M2  or  E1 M2  or  E1;M2 :"
            call flush_answer_prompt()
            call read_input_record(input_unit,record,status,message)
            if (status /= 0) call fail_input_answer(status,"transition specifications",abort_handler)
            call parse_requests(record,codes,n)
            if (n > 0) exit
            write(error_unit,'(a)') "Enter E or M followed by one digit from 1 to 9. Reenter the list."
        end do
        restrictions = 0
        do i = 1,n
            if (codes(i) /= 1 .and. codes(i) /= 2) cycle
            if (read_yes_no(merge("M1","E2",codes(i)==1)// &
                " transitions only between levels with different J? (y/n)",abort_handler)) restrictions(i) = 1
        end do
    end subroutine read_requests

    subroutine set_requests(codes, restrictions)
        use input_error_handling, only: fail_file_io
        integer, intent(in) :: codes(:), restrictions(:)
        integer :: allocation_status
        integer :: i

        if (allocated(requests)) deallocate(requests)
        allocate(requests(size(codes)),stat=allocation_status)
        if (allocation_status /= 0) call fail_file_io("Allocate multipole list",allocation_status,"Insufficient memory")
        do i = 1,size(codes)
            associate (op => requests(i))
                op%code = codes(i)
                op%rank = abs(op%code)
                op%parity = sign(1,op%code)
                op%electric = op%parity == (-1)**op%rank
                op%different_j = restrictions(i) /= 0
                write(op%name,'(a,i1)') merge("E","M",op%electric),op%rank
            end associate
        end do
    end subroutine set_requests
end module transition_multipoles
