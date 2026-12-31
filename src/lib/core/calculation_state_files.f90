! Shared state-name input and paths for Suite calculations.
module calculation_state_files
    ! Module dependencies
    use terminal_output, only: write_line, report_csf_inputs
    use iso_fortran_env, only: input_unit, error_unit, output_unit, iostat_end
    use input_error_handling, only: abort_input, read_input_record, fail_file_io
    use run_timer, only: write_run_stage
    use yes_no_input, only: read_yes_no
    implicit none (type, external)

    ! Module interface
    private
    public :: state_files, state_name_length, read_state_name, read_state_settings, files_for_state
    public :: read_state_entry, read_state_pair, property_state_arguments, resolve_mixing_file
    public :: state_pair_output_path
    public :: mpi_rank_label, named_angular_output, serial_angular_path
    public :: orbital_input_path, mixing_input_path, ci_mixing_suffix, ci_solver_log_suffix
    public :: natural_orbital_path, isotope_shift_report_path
    public :: lsj_output_stem, lsj_label_path, transition_csv_path
    public :: descriptor_input_path, descriptor_path
    public :: rci_restart_path
    public :: check_orbital_output
    public :: report_state_inputs

    ! Module constants
    ! Maximum input length, excluding the trailing blank used by legacy filename consumers.
    integer, parameter :: state_name_length = 127
    character(*), parameter :: orbital_suffix = ".wfn", mixing_suffix = ".mix", ci_mixing_suffix = ".cimix"
    character(*), parameter :: ci_solver_log_suffix = ".ci-solver.log"
    character(*), parameter :: initial_orbital_suffix = ".initial.wfn"
    character(*), parameter, public :: spin_angular_prefix = "spin-angular"
    character(*), parameter :: descriptor_suffix = "_desc.parquet"

    ! Derived types
    type :: state_files
        ! Components
        character(:), allocatable :: descriptors, header, initial_orbitals, orbitals, mixing
        character(:), allocatable :: temporary, angular_log, angular_debug
        character(:), allocatable :: estimate_summary, estimate_debug, scf_log, scf_summary, scf_debug
    end type
contains
    subroutine report_state_inputs(name, use_ci, log_unit, include_orbitals)
        character(*), intent(in) :: name
        logical, intent(in) :: use_ci
        integer, optional, intent(in) :: log_unit
        logical, optional, intent(in) :: include_orbitals
        integer :: unit
        logical :: report_orbitals
        type(state_files) :: files

        unit = output_unit
        if (present(log_unit)) unit = log_unit
        report_orbitals = .true.
        if (present(include_orbitals)) report_orbitals = include_orbitals
        files = files_for_state(name)
        call write_run_stage("Input", unit)
        call write_line(unit, "  State             "//name)
        call report_csf_inputs(unit, files%descriptors, files%header)
        call write_line(unit, "  Mixing            "//mixing_input_path(name, use_ci))
        if (report_orbitals) call write_line(unit, "  Radial orbitals   "//files%orbitals)
    end subroutine report_state_inputs
    function files_for_state(name) result(files)
        ! Arguments
        character(*), intent(in) :: name
        type(state_files) :: files
        files%descriptors      = descriptor_input_path(name)
        files%header           = trim(name)//"_header.toml"
        files%initial_orbitals = trim(name)//initial_orbital_suffix
        files%orbitals         = orbital_input_path(name)
        files%mixing           = mixing_input_path(name, .false.)
        files%temporary        = trim(name)//".tmp"
        files%angular_log      = trim(name)//"."//spin_angular_prefix//".log"
        files%angular_debug    = trim(name)//".rangular.dbg"
        files%estimate_summary = trim(name)//".wfn-estimator.summary"
        files%estimate_debug   = trim(name)//".wfn-estimator.dbg"
        files%scf_log          = trim(name)//".mcdhf.log"
        files%scf_summary      = trim(name)//".rmcdhf.summary"
        files%scf_debug        = trim(name)//".rmcdhf.dbg"
    end function

    function serial_angular_path(state) result(path)
        character(*), intent(in) :: state
        character(:), allocatable :: path
        integer :: first
        first = scan(trim(state),"/"//achar(92),back=.true.)+1
        if (len_trim(state)-first+1 >= 7) then
            if (state(first:first+3) == "mpi_" .and. verify(trim(state(first+4:)),"0123456789") == 0) &
                error stop "State name conflicts with a reserved MPI angular shard"
        end if
        path = trim(state)//".spin-angular"
    end function

    pure function mpi_rank_label(rank) result(label)
        integer, intent(in) :: rank
        character(:), allocatable :: label
        character(range(rank)+2) :: digits

        write(digits, "(i0.3)") rank
        label = trim(digits)
    end function mpi_rank_label

    function rci_restart_path(name, rank) result(path)
        character(*), intent(in) :: name
        integer, optional, intent(in) :: rank
        character(:), allocatable :: path

        path = trim(name)//".rci"
        if (present(rank)) path = path//".rank"//mpi_rank_label(rank)
        path = path//".restart"
    end function

    function natural_orbital_path(name, from_ci) result(path)
        character(*), intent(in) :: name
        logical, intent(in) :: from_ci
        character(:), allocatable :: path

        path = source_report_stem(name, from_ci)//".natural-orbitals"
    end function natural_orbital_path

    function isotope_shift_report_path(name, from_ci) result(path)
        character(*), intent(in) :: name
        logical, intent(in) :: from_ci
        character(:), allocatable :: path

        path = source_report_stem(name, from_ci)//".isotope-shift"
    end function isotope_shift_report_path

    function lsj_output_stem(name, from_ci) result(stem)
        character(*), intent(in) :: name
        logical, intent(in) :: from_ci
        character(:), allocatable :: stem

        stem = source_report_stem(name, from_ci)//".lsj"
    end function lsj_output_stem

    function lsj_label_path(name, from_ci) result(path)
        character(*), intent(in) :: name
        logical, intent(in) :: from_ci
        character(:), allocatable :: path

        path = lsj_output_stem(name, from_ci)//".labels"
    end function lsj_label_path

    ! Preserve flat output names when they fit in one POSIX filesystem component.
    function state_pair_output_path(initial_state, final_state, suffix, directory, prefix, create_directory) result(path)
        use posix_services, only: make_directory
        character(*), intent(in) :: initial_state, final_state, suffix
        character(*), optional, intent(in) :: directory, prefix
        logical, optional, intent(in) :: create_directory
        character(:), allocatable :: path, output_directory_prefix
        integer, parameter :: filename_limit = 255
        integer :: directory_creation_status
        logical :: ensure_output_directory

        output_directory_prefix = ""
        if (present(directory)) output_directory_prefix = trim(directory)//"/"
        path = trim(initial_state)//"."//trim(final_state)//suffix
        if (present(prefix)) path = prefix//path
        if (len(path) <= filename_limit) then
            path = output_directory_prefix//path
            return
        end if

        output_directory_prefix = output_directory_prefix//"state-pairs/"//trim(initial_state)
        ensure_output_directory = .true.
        if (present(create_directory)) ensure_output_directory = create_directory
        if (ensure_output_directory) then
            call make_directory(output_directory_prefix, directory_creation_status)
            if (directory_creation_status /= 0) &
                call fail_file_io("Cannot create state pair directory",directory_creation_status,output_directory_prefix)
        end if
        path = output_directory_prefix//"/"//trim(final_state)//suffix
    end function state_pair_output_path

    function transition_csv_path(initial_state, final_state, from_ci, with_phase, directory) result(path)
        character(*), intent(in) :: initial_state, final_state
        logical, intent(in) :: from_ci, with_phase
        character(*), optional, intent(in) :: directory
        character(:), allocatable :: path, suffix

        suffix = source_report_stem("", from_ci)//".transition"
        if (with_phase) suffix = suffix//".phase"
        path = state_pair_output_path(initial_state, final_state, suffix//".csv", directory)
    end function transition_csv_path

    function source_report_stem(name, from_ci) result(stem)
        character(*), intent(in) :: name
        logical, intent(in) :: from_ci
        character(:), allocatable :: stem

        stem = trim(name)//trim(merge(".ci   ", ".mcdhf", from_ci))
    end function source_report_stem

    ! Accept an explicit mixing file or resolve a state to one of its existing mixing files.
    function resolve_mixing_file(entry, interactive) result(path)
        use run_report, only: terminal_report, stage_input
        ! Arguments
        character(*), intent(in) :: entry
        logical, intent(in) :: interactive
        character(:), allocatable :: path, scf_path, ci_path

        ! Local declarations
        logical :: exists, has_scf, has_ci
        integer :: suffix_start, state_validation_status, basename_start
        path = entry
        suffix_start = index(path, ".", back=.true.)
        if (suffix_start > 0) then
            select case (path(suffix_start:))
            case (".m", ".M", ".cm", ".cM", ".Cm", ".CM")
                call resolution_error("Use a .mix or .cimix mixing file: "//path)
            end select
        end if
        inquire(file=path, exist=exists)
        if (exists) return
        basename_start = scan(path, "/"//achar(92), back=.true.) + 1
        call validate_state_name(path(basename_start:), state_name_length, state_validation_status)
        if (state_validation_status /= 0) call resolution_error("Invalid state name or missing mixing file: "//entry)
        scf_path = mixing_input_path(entry, .false.)
        ci_path = mixing_input_path(entry, .true.)
        inquire(file=scf_path, exist=has_scf)
        inquire(file=ci_path, exist=has_ci)
        if (has_ci .and. has_scf) then
            if (.not. interactive) call resolution_error("Both mixing files exist: specify "//scf_path//" or "//ci_path)
            write(output_unit,"(A)") "Mixing coefficients from a CI calc.? (y/n)"
            has_ci = read_yes_no()
        end if
        if (has_scf) path = scf_path
        if (has_ci) path = ci_path
    contains
        subroutine resolution_error(message)
            character(*), intent(in) :: message
            type(terminal_report) :: report

            call report%error(stage_input, message)
            error stop 1, quiet=.true.
        end subroutine
    end function

    ! An archived state A.initial may still own the path A.initial.wfn.
    subroutine check_orbital_output(path, writing_initial)
        ! Arguments
        character(*), intent(in) :: path
        logical, intent(in) :: writing_initial

        ! Local declarations
        character(:), allocatable :: conflicting_state_prefix
        integer :: state_stem_length
        logical :: orbital_path_exists, conflicting_header_exists, conflicting_descriptors_exist
        state_stem_length = len_trim(path) - len(initial_orbital_suffix)
        if (state_stem_length < 1) return
        if (path(state_stem_length+1:) /= initial_orbital_suffix) return
        inquire(file=path, exist=orbital_path_exists)
        if (.not. orbital_path_exists) return
        conflicting_state_prefix = path(:state_stem_length)
        if (writing_initial) conflicting_state_prefix = conflicting_state_prefix//".initial"
        inquire(file=conflicting_state_prefix//"_header.toml", exist=conflicting_header_exists)
        inquire(file=descriptor_input_path(conflicting_state_prefix), exist=conflicting_descriptors_exist)
        if (conflicting_header_exists .or. conflicting_descriptors_exist) then
            write(error_unit,"(A)") "Orbital path also belongs to state "//conflicting_state_prefix//": "//trim(path)
            error stop "Use separate calculation directories for these states"
        end if
    end subroutine

    function descriptor_input_path(name) result(path)
        character(*), intent(in) :: name
        character(:), allocatable :: path

        path = trim(name)//descriptor_suffix
    end function

    ! Accept an explicit Parquet path or derive one from the state name.
    function descriptor_path(state_name) result(path)
        ! Arguments
        character(len=*), intent(in) :: state_name
        character(len=:), allocatable :: path

        ! Local declarations
        character(len=:), allocatable :: trimmed_name
        integer :: name_length
        trimmed_name = trim(state_name)
        name_length = len(trimmed_name)
        if (name_length >= 8) then
            if (trimmed_name(name_length-7:) == ".parquet") then
                path=trimmed_name
                return
            end if
        end if
        path = descriptor_input_path(trimmed_name)
    end function descriptor_path

    function orbital_input_path(name) result(path)
        ! Arguments
        character(*), intent(in) :: name
        character(:), allocatable :: path
        path = trim(name)//orbital_suffix
    end function

    function mixing_input_path(name, from_ci) result(path)
        ! Arguments
        character(*), intent(in) :: name
        logical, intent(in) :: from_ci
        character(:), allocatable :: path
        if (from_ci) then
            path = trim(name)//ci_mixing_suffix
        else
            path = trim(name)//mixing_suffix
        end if
    end function

    ! Explicit CLI inputs and profiling files must not alias the angular writer.
    logical function named_angular_output(basename)
        ! Arguments
        character(*), intent(in) :: basename

        ! Local declarations
        character(:), allocatable :: stem, channel
        integer :: suffix_separator_index
        named_angular_output = .false.
        suffix_separator_index = index(basename, ".", back=.true.)
        if (suffix_separator_index == 0) return
        stem = basename(:suffix_separator_index-1)
        channel = stem(index(stem, ".", back=.true.)+1:)
        select case (basename(suffix_separator_index+1:))
        case ("spin-angular-index","spin-angular")
            named_angular_output = .true.
        case ("lbl-source")
            named_angular_output = channel == "spin-angular" .or. channel == "spin-angular-index"
        case ("log")
            named_angular_output = channel == spin_angular_prefix .or. channel == "rangular"
        case ("dbg")
            named_angular_output = channel == "rangular"
        case default
            ! Reserve current lock/staging names, including all external-sort siblings.
            if (index(basename,".spin-angular.part") > 0 .or. index(basename,".spin-angular.lock") > 0 .or. &
                index(basename,".spin-angular-index.part-") > 0) then
                named_angular_output = .true.
                return
            end if
            if (len(basename)-suffix_separator_index /= 2 .or. verify(basename(suffix_separator_index+1:), "0123456789") /= 0) &
                return
            if (len(channel) >= 6) then
                if (verify(channel(4:), "0123456789") == 0) channel = channel(:3)
            end if
            named_angular_output = channel == "tmp" .or. stem == spin_angular_prefix
        end select
    end function

    ! Read a complete record before applying the destination's name limit.
    ! The energy-levels command accepts explicit paths and uses blank input or EOF to finish.
    subroutine read_state_entry(record, status, role, message)
        ! Arguments
        character(:), allocatable, intent(out) :: record
        integer, intent(out) :: status
        character(*), optional, intent(in) :: role
        character(*), optional, intent(out) :: message

        ! Local declarations
        character(256) :: io_message
        if (present(role)) write(output_unit,"(A)",advance="no") trim(role)//" - "
        write(output_unit,"(A)") "Name of state:"
        flush(output_unit)
        call read_input_record(input_unit, record, status, io_message)
        if (status == 0 .or. (status == iostat_end .and. len(record) > 0)) write(output_unit,"(A)") ""
        if (present(message) .and. status /= 0) message = io_message
    end subroutine

    subroutine validate_state_name(name, limit, status)
        ! Arguments
        character(*), intent(in) :: name
        integer, intent(in) :: limit
        integer, intent(out) :: status

        ! Local declarations
        integer :: character_index, character_code
        status = 2
        if (len(name) == 0 .or. len(name) > limit) return
        if (scan(name, "./"//achar(92)) /= 0) return
        do character_index = 1, len(name)
            character_code = iachar(name(character_index:character_index))
            if (character_code <= 32 .or. character_code == 127) return
        end do
        status = 0
    end subroutine

    ! Reserve the trailing blank used by existing filename consumers.
    subroutine assign_state_name(text, name, status)
        ! Arguments
        character(*), intent(in) :: text
        character(*), intent(out) :: name
        integer, intent(out) :: status

        ! Local declarations
        integer :: limit
        limit = min(len(name)-1, state_name_length)
        call validate_state_name(text, limit, status)
        if (status == 0) then
            name = text
        else
            name = ""
            write(error_unit,"(A,I0,A)") "Error [Input] Invalid state name. Enter 1 to ", limit, &
                " characters without dots, whitespace, control characters, or directory separators."
        end if
    end subroutine

    subroutine read_state_name(name, role, status)
        ! Arguments
        character(*), intent(out) :: name
        character(*), optional, intent(in) :: role
        integer, optional, intent(out) :: status

        ! Local declarations
        character(:), allocatable :: state_input_record
        character(256) :: io_message
        integer :: state_input_status
        integer :: entry_read_status
        call read_state_entry(state_input_record, entry_read_status, role, io_message)
        if (entry_read_status == 0 .or. (entry_read_status == iostat_end .and. len(state_input_record) > 0)) then
            call assign_state_name(state_input_record, name, state_input_status)
        else
            name = ""
            write(error_unit,"(A)") "Error [Input] Cannot read state name: "//trim(io_message)
            state_input_status = 2
        end if
        if (present(status)) then
            status = state_input_status
        else if (state_input_status /= 0) then
            error stop 1
        end if
    end subroutine

    subroutine read_state_pair(first, second, roles, status)
        ! Arguments
        character(*), intent(out) :: first, second
        character(*), optional, intent(in) :: roles(2)
        integer, optional, intent(out) :: status

        ! Local declarations
        character(*), parameter :: default_roles(2) = [character(13) :: "Initial state", "Final state"]
        character(len(first)) :: first_name
        character(len(second)) :: second_name
        integer :: pair_input_status

        if (present(roles)) then
            call read_state_name(first_name, roles(1), pair_input_status)
            if (pair_input_status == 0) call read_state_name(second_name, roles(2), pair_input_status)
        else
            call read_state_name(first_name, default_roles(1), pair_input_status)
            if (pair_input_status == 0) call read_state_name(second_name, default_roles(2), pair_input_status)
        end if
        if (pair_input_status == 0) then
            first = first_name
            second = second_name
        else
            first = ""
            second = ""
        end if
        if (present(status)) then
            status = pair_input_status
        else if (pair_input_status /= 0) then
            error stop 1
        end if
    end subroutine

    subroutine read_state_settings(question, answer, abort_handler)
        ! Arguments
        character(*), intent(in) :: question
        logical, intent(out) :: answer
        procedure(abort_input), optional :: abort_handler
        answer = read_yes_no(question, abort_handler)
    end subroutine

    ! Positional state and CI selection shared by property programs with a CLI.
    ! Only density calculations expose the optional ordering argument.
    subroutine property_state_arguments(program, name, mixing_file_kind, status, ordering)
        ! Arguments
        character(*), intent(in) :: program
        character(*), intent(out) :: name
        integer, intent(inout) :: mixing_file_kind
        integer, intent(out) :: status
        integer, optional, intent(inout) :: ordering

        ! Local declarations
        character(:), allocatable :: argument_value, usage_message
        integer :: argument_index, argument_length, argument_read_status
        name = ""
        status = 0
        do argument_index = 1, command_argument_count()
            call get_command_argument(argument_index, length=argument_length)
            allocate(character(argument_length) :: argument_value)
            call get_command_argument(argument_index, value=argument_value, status=argument_read_status)
            if (argument_read_status /= 0 .or. argument_length == 0) then
                status = 2
                exit
            end if
            select case (argument_value)
            case ("-h", "--help")
                status = 1
            case ("--ci")
                mixing_file_kind = 0
            case ("--nonci")
                mixing_file_kind = 1
            case ("--order=1", "--order=2")
                if (present(ordering)) then
                    ordering = merge(1, 2, argument_value == "--order=1")
                else
                    status = 2
                end if
            case default
                if (argument_index == 1 .and. index(argument_value,"--") /= 1) then
                    call assign_state_name(argument_value, name, status)
                else
                    write(error_unit,"(A)") "Unrecognized argument: "//argument_value
                    status = 2
                end if
            end select
            if (status /= 0) exit
            deallocate(argument_value)
        end do
        if (status == 0 .and. name == "") status = 2
        if (status /= 0) then
            usage_message = "Usage: "//program//" name [--ci|--nonci]"
            if (present(ordering)) usage_message = usage_message//" [--order=1|--order=2]"
            if (status == 1) then
                write(output_unit,"(A)") usage_message
            else
                write(error_unit,"(A)") usage_message
            end if
        end if
    end subroutine
end module calculation_state_files
