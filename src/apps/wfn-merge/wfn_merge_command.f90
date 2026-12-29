module wfn_merge_command
    use, intrinsic :: iso_fortran_env, only: output_unit
    use cal_constants, only: max_orbitals
    implicit none (type, external)
    private
    public :: merge_request, parse_command, usage

    type :: source_request
        character(:), allocatable :: path, mapping
    end type
    type :: merge_request
        character(:), allocatable :: mode, input, output, mapping, report_dir, header, descriptor
        type(source_request), allocatable :: sources(:)
    end type
contains
    subroutine usage()
        write(output_unit,"(a)") "Usage: wfn-merge select --input FILE --map '7s=12s,7d-=12d-' --output FILE --report-dir DIR", &
            "       wfn-merge inspect --base FILE --source FILE --map MAP [...] [--header FILE] --report-dir DIR", &
            "       wfn-merge merge --base FILE --source FILE --map MAP [...] --header FILE --output FILE --report-dir DIR", &
            "       wfn-merge verify --input FILE --header FILE --descriptor FILE --report-dir DIR", &
            "Repeat --source FILE --map MAP in projection order. Only n may change.", &
            "select copies unchanged payloads. inspect runs merge checks without writing a WFN.", &
            "verify reads an existing merge report. Other destinations must be new.", &
            "Exit codes: 0 success, 1 publication failure, 2 command error, 3 input or mapping error, 4 numerical rejection."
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
        type(merge_request), intent(out) :: request
        logical, intent(out) :: help
        character(:), allocatable, intent(out) :: problem
        integer :: i, count, groups
        logical :: selecting, pending, verifying
        character(:), allocatable :: option, value

        count = command_argument_count()
        help = .false.
        if (count == 0) then
            problem = "Missing command"
            return
        end if
        request%mode = argument(1)
        help = request%mode == "--help" .or. request%mode == "-h"
        if (help) return
        selecting = request%mode == "select"
        verifying = request%mode == "verify"
        if (.not. selecting .and. .not. verifying .and. request%mode /= "inspect" .and. request%mode /= "merge") then
            problem = "Unknown command "//request%mode
            return
        end if
        groups = 0
        pending = .false.
        allocate(request%sources(min(max_orbitals,count/2)))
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
            if (pending .and. option /= "--map") then
                problem = "Each --source must be followed immediately by --map"
                return
            end if
            select case (option)
            case ("--input","--base")
                if (allocated(request%input) .or. ((selecting .or. verifying) .neqv. (option == "--input"))) exit
                request%input = value
            case ("--source")
                if (selecting .or. verifying .or. groups == size(request%sources)) exit
                groups = groups+1
                request%sources(groups)%path = value
                pending = .true.
            case ("--header")
                if (selecting .or. allocated(request%header)) exit
                request%header = value
            case ("--descriptor")
                if (.not. verifying .or. allocated(request%descriptor)) exit
                request%descriptor = value
            case ("--output")
                if (verifying .or. allocated(request%output) .or. request%mode == "inspect") exit
                request%output = value
            case ("--map")
                if (pending) then
                    request%sources(groups)%mapping = value
                    pending = .false.
                else if (selecting .and. .not. allocated(request%mapping)) then
                    request%mapping = value
                else
                    exit
                end if
            case ("--report-dir")
                if (allocated(request%report_dir)) exit
                request%report_dir = value
            case default
                problem = "Unknown option "//option
                return
            end select
        end do
        if (i <= count) then
            problem = "Unexpected or repeated option "//option
        else if (.not. allocated(request%input) .or. .not. allocated(request%report_dir)) then
            problem = "Input file and --report-dir required"
        else if (verifying) then
            if (.not. allocated(request%header) .or. .not. allocated(request%descriptor)) &
                problem = "verify requires --header and --descriptor"
        else if (request%mode /= "inspect" .and. .not. allocated(request%output)) then
            problem = "Missing --output"
        else if (selecting .and. .not. allocated(request%mapping)) then
            problem = "Missing --map"
        else if (.not. selecting .and. (pending .or. groups == 0)) then
            problem = "Expected --source FILE --map MAP"
        else if (request%mode == "merge" .and. .not. allocated(request%header)) then
            problem = "merge requires --header"
        end if
        request%sources = request%sources(:groups)
    end subroutine
end module wfn_merge_command
