module wfn_merge_command
    use, intrinsic :: iso_fortran_env, only: output_unit
    implicit none (type, external)
    private
    public :: selection_request, parse_command, usage

    type :: selection_request
        character(:), allocatable :: input, output, mapping, report_dir
    end type
contains
    subroutine usage()
        write(output_unit,"(a)") "Usage: wfn-merge select --input FILE --map '7s=12s,7d-=12d-' --output FILE --report-dir DIR", &
            "Select columns in map order. Only n may change. No projection or normalization.", &
            "Both destinations must be new, with existing parent directories.", &
            "Exit codes: 0 success, 1 publication failure, 2 command error, 3 input or mapping error."
    end subroutine

    function argument(i) result(value)
        integer, intent(in) :: i
        character(:), allocatable :: value
        integer :: length
        call get_command_argument(i,length=length)
        allocate(character(length) :: value)
        if (length > 0) call get_command_argument(i,value)
    end function

    subroutine parse_command(request, help, problem)
        type(selection_request), intent(out) :: request
        logical, intent(out) :: help
        character(:), allocatable, intent(out) :: problem
        integer :: i, count
        character(:), allocatable :: option, value

        count = command_argument_count()
        help = .false.
        if (count == 0) then
            problem = "Missing command"
            return
        end if
        option = argument(1)
        help = option == "--help" .or. option == "-h"
        if (help) return
        if (option /= "select") then
            problem = "Only select is available"
            return
        end if
        do i = 2, count, 2
            option = argument(i)
            help = option == "--help" .or. option == "-h"
            if (help) return
            if (i == count) then
                problem = "Missing value after "//option
                return
            end if
            value = argument(i+1)
            if (len_trim(value) == 0 .or. len_trim(value) /= len(value) .or. index(value,"--") == 1) then
                problem = "Empty or invalid value after "//option
                return
            end if
            select case (option)
            case ("--input")
                if (allocated(request%input)) exit
                request%input = value
            case ("--output")
                if (allocated(request%output)) exit
                request%output = value
            case ("--map")
                if (allocated(request%mapping)) exit
                request%mapping = value
            case ("--report-dir")
                if (allocated(request%report_dir)) exit
                request%report_dir = value
            case default
                problem = "Unknown option "//option
                return
            end select
        end do
        if (i <= count) then
            problem = "Repeated option "//option
        else if (.not. allocated(request%input) .or. .not. allocated(request%output) .or. &
            .not. allocated(request%mapping) .or. .not. allocated(request%report_dir)) then
            problem = "select requires --input, --map, --output and --report-dir"
        end if
    end subroutine
end module wfn_merge_command
