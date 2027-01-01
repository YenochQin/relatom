! Only rank zero interprets the invocation and opens the file. Resolve
! relative paths before any MPI rank changes to its scratch directory.
module config_file
    use iso_c_binding, only: c_char, c_int, c_null_char, c_funptr, c_funloc
    use iso_fortran_env, only: error_unit, output_unit
    use grasp_parameters, only: max_radial_points, max_orbitals, max_path_length
    implicit none (type, external)
    private
    public :: report_angular_identity
    public :: argument, select_config, read_toml, usage
    character(*), parameter :: default_file = "relatom.toml"
    character(:), allocatable, protected, public :: config_path
    character(:), allocatable :: packet
    interface
        integer(c_int) function relatom_read_config(path, app, parallel, grid, capacity, limit, receive) bind(c)
            import c_int, c_char, c_funptr
            implicit none (type, external)
            character(c_char), intent(in) :: path(*), app(*)
            integer(c_int), value :: parallel, grid, capacity, limit
            type(c_funptr), value :: receive
        end function
    end interface
contains
    ! Query before MPI initialization. No job files or scratch directories are opened.
    logical function report_angular_identity() result(requested)
        use angular_screening, only: angular_identity

        requested = .false.
        if (command_argument_count() /= 1) return
        if (argument(1) /= "--angular-identity") return
        write(*,'(a,4z16.16)') "ANG-CSFS ",angular_identity
        requested = .true.
    end function

    function argument(i) result(value)
        integer, intent(in) :: i
        character(:), allocatable :: value
        integer :: n, status

        call get_command_argument(i,length=n,status=status)
        if (status/=0 .or. n<=0) then
            value = ""
            return
        end if
        allocate(character(n) :: value)
        call get_command_argument(i,value,status=status)
        if (status/=0 .or. len_trim(value)/=n) value = ""
    end function

    subroutine usage(app,parallel,status)
        character(*), intent(in) :: app
        logical, intent(in) :: parallel
        integer, intent(in) :: status
        integer :: unit
        character(:), allocatable :: program

        unit = merge(output_unit,error_unit,status==0)
        program = argument(0)
        if (program=="") then
            program = app
            if (parallel) program = app//"_mpi"
        else
            program = program(scan(program,"/"//achar(92),back=.true.)+1:)
        end if
        write(unit,"(a)") "Usage: "//program//" [-c FILE] | --check-config [FILE] | --help", &
            "Reads ["//app//"] from "//default_file//" in the launch directory by default.", &
            "Use -c FILE to select a different TOML file. Calculation parameters belong in TOML."
    end subroutine

    subroutine select_config(path,check,help,next,status)
        character(:), allocatable, intent(out) :: path
        logical, intent(out) :: check,help
        integer, intent(out) :: next,status
        integer :: n

        status = 0
        path = default_file
        next = 1
        check = .false.
        help = .false.
        n = command_argument_count()
        if (n==0) return
        select case (argument(1))
        case ("-h","--help")
            help = .true.
            next = 2
        case ("-c")
            path = argument(2)
            next = 3
        case ("--check-config")
            check = .true.
            next = 2
            if (n>=2) then
                path = argument(2)
                next = 3
            end if
        end select
        if (path=="" .or. index(path,"-")==1) status = 2
        if ((check.or.help).and.next<=n) status = 2
    end subroutine

    subroutine receive_packet(bytes,n) bind(c)
        integer(c_int), value :: n
        character(c_char), intent(in) :: bytes(n)
        integer :: i
        allocate(character(n) :: packet)
        do i=1,n
            packet(i:i) = bytes(i)
        end do
    end subroutine

    subroutine read_toml(path,app,parallel,bytes,status)
        character(*), intent(in) :: path,app
        logical, intent(in) :: parallel
        character(:), allocatable, intent(out) :: bytes
        integer, intent(out) :: status

        status = relatom_read_config(path//c_null_char,app//c_null_char,merge(1,0,parallel), &
            max_radial_points,max_orbitals,max_path_length,c_funloc(receive_packet))
        if (status==0) then
            call move_alloc(packet,bytes)
            config_path = path
        end if
    end subroutine
end module config_file
