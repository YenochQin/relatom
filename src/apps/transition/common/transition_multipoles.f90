! One ordered list for input, selection, angular generation and reporting.
module transition_multipoles
    use application_config, only: cfg_join, cfg_flag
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
    ! Validate all tokens before exposing the multipole count.
    subroutine parse_requests(record, codes, n)
        character(*), intent(in) :: record
        integer, intent(out) :: codes(max_requests), n
        integer :: first, last, rank, code, used, parsed(max_requests)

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
            if (.not.any(parsed(:used) == code)) then
                used = used + 1
                parsed(used) = code
            end if
            first = first + 3
        end do
        codes(:used) = parsed(:used)
        n = used
    end subroutine parse_requests

    subroutine read_requests(codes, restrictions, n)
        integer, intent(out) :: codes(max_requests), restrictions(max_requests), n
        call parse_requests(cfg_join("multipoles"),codes,n)
        restrictions = 0
        where (codes==1 .and. cfg_flag("m1_different_j")) restrictions = 1
        where (codes==2 .and. cfg_flag("e2_different_j")) restrictions = 1
        return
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
