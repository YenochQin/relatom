! Shared paths for Suite calculations.
module calculation_state_files
    ! Module dependencies
    use iso_fortran_env, only: error_unit
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: state_files, state_name_length, files_for_state
    public :: state_pair_output_path
    public :: mpi_rank_label, named_angular_output, serial_angular_path
    public :: orbital_input_path, mixing_input_path, ci_mixing_suffix
    public :: natural_orbital_path, isotope_shift_report_path
    public :: lsj_output_stem, lsj_label_path, transition_csv_path
    public :: descriptor_input_path, descriptor_path
    public :: rci_restart_path
    public :: check_orbital_output

    ! Module constants
    ! Maximum input length, excluding the trailing blank used by legacy filename consumers.
    integer, parameter :: state_name_length = 127
    character(*), parameter :: orbital_suffix = ".wfn", mixing_suffix = ".mix", ci_mixing_suffix = ".cimix"
    character(*), parameter :: initial_orbital_suffix = ".initial.wfn"
    character(*), parameter, public :: spin_angular_prefix = "spin-angular"
    character(*), parameter :: descriptor_suffix = "_desc.parquet"

    ! Derived types
    type :: state_files
        ! Components
        character(:), allocatable :: descriptors, header, initial_orbitals, orbitals, mixing
        character(:), allocatable :: temporary
        character(:), allocatable :: estimate_summary, scf_summary
    end type
contains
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
        files%estimate_summary = trim(name)//".wfn-estimator.summary"
        files%scf_summary      = trim(name)//".rmcdhf.summary"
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

    ! Explicit inputs must not alias the angular writer.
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
end module calculation_state_files
