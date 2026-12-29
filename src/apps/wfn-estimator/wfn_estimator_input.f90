! Parse command-line options and load orbital metadata from the RelAtom CSF TOML header.
module wfn_estimator_input
    ! Module dependencies
    use iso_fortran_env, only: error_unit
    use radial_header_table, only: radial_header, read_radial_header
    use grasp_parameters, only: csf_orbital_letters
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa, orbital_l, orbital_two_j, &
        orbital_symmetry_labels
    use atomic_calculation_state, only: electron_count
    implicit none (type, external)

    ! Module interface
    private
    public :: radial_input_options, parse_radial_options, load_radial_header

    ! Derived types
    type :: radial_input_options
        ! Components
        character(len=:), allocatable :: header_path
    end type radial_input_options

contains

    subroutine require_input(condition, message)
        ! Arguments
        logical, intent(in) :: condition
        character(len=*), intent(in) :: message
        if (.not. condition) then
            write(error_unit, "(A)") "Error [Input] wfn-estimator input: "//message
            error stop 1
        end if
    end subroutine require_input

    subroutine read_argument(argument_index, argument_value)
        ! Arguments
        integer, intent(in) :: argument_index
        character(len=:), allocatable, intent(out) :: argument_value

        ! Local declarations
        integer :: argument_length, argument_status
        call get_command_argument(argument_index, length=argument_length, status=argument_status)
        call require_input(argument_status == 0 .and. argument_length > 0, "missing command argument; use --help")
        allocate(character(len=argument_length) :: argument_value)
        call get_command_argument(argument_index, value=argument_value, status=argument_status)
        call require_input(argument_status == 0, "cannot read command argument")
    end subroutine read_argument

    subroutine parse_radial_options(input_options)
        ! Arguments
        use, intrinsic :: iso_fortran_env, only: output_unit
        type(radial_input_options), intent(out) :: input_options

        ! Local declarations
        character(len=:), allocatable :: argument
        logical :: header_option_seen
        integer :: argument_index
        input_options%header_path = ""
        header_option_seen = .false.
        argument_index = 1
        do while (argument_index <= command_argument_count())
            call read_argument(argument_index, argument)
            select case (argument)
            case ("--header")
                call require_input(.not. header_option_seen, "duplicate --header")
                call read_argument(argument_index+1, input_options%header_path)
                header_option_seen = .true.
            case ("--help")
                write (output_unit, "(A)")  "Usage: wfn-estimator [--header FILE.toml]"
                write (output_unit, "(A)")  "Prepare initial radial orbitals for MCDHF."
                write (output_unit, "(A)")  "Uses nucleus.nml and NAME_header.toml for the selected state."
                write (output_unit, "(A)")  "Use --header to select a different TOML header."
                write (output_unit, "(A)")  "Choose how to initialize each orbital. Output: NAME.initial.wfn."
                stop
            case default
                call require_input(.false., "unknown option "//argument//"; use --help")
            end select
            argument_index = argument_index + 2
        end do
    end subroutine parse_radial_options

    subroutine load_radial_header(input_options, core_subshell_count)
        ! Arguments
        type(radial_input_options), intent(in) :: input_options
        integer, intent(out) :: core_subshell_count

        ! Local declarations
        type(radial_header) :: header
        character(:), allocatable :: problem
        integer :: orbital_index, angular_momentum

        call read_radial_header(input_options%header_path, header, problem)
        if (allocated(problem)) call require_input(.false.,problem)
        orbital_count = header%count
        core_subshell_count = header%core_count
        electron_count = header%electrons
        orbital_principal_n(:orbital_count) = header%n
        orbital_kappa(:orbital_count) = header%kappa
        orbital_l(:orbital_count) = header%l
        orbital_two_j(:orbital_count) = 2*abs(header%kappa)-1
        do orbital_index = 1, orbital_count
            angular_momentum = header%l(orbital_index)
            orbital_symmetry_labels(orbital_index) = csf_orbital_letters(angular_momentum+1:angular_momentum+1)// &
                merge("-", " ", header%kappa(orbital_index) > 0)
        end do
    end subroutine load_radial_header
end module wfn_estimator_input
