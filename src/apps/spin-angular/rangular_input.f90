! Parse file and calculation options for the serial angular-coefficient generator.
module rangular_input
    ! Module dependencies
    use calculation_state_files, only: named_angular_output
    use csf_descriptor_reader, only: descriptor_source, open_descriptor_source, close_descriptor_source, &
        install_descriptor_header, read_descriptor_block
    use angular_record_trace, only: open_angular_record_trace
    use rangular_profile, only: open_stage_profile
    use rangular_reuse, only: configure_angular_reuse
    implicit none (type, external)

    ! Module interface
    private
    public :: angular_input_options, parse_angular_options, load_angular_header, load_angular_block, close_angular_input

    ! Derived types
    type :: angular_input_options
        ! Components
        character(len=:), allocatable :: input_filename, timings_filename, header_filename, records_filename
        character(:), allocatable :: lbl_directory
        logical :: save_lbl = .false.
        type(descriptor_source) :: descriptors
    end type angular_input_options
contains
    subroutine reject_output_filename(filename)
        ! Arguments
        character(len=*), intent(in) :: filename

        ! Local declarations
        character(len=:), allocatable :: basename
        integer :: separator_position
        separator_position = scan(filename, "/\", back=.true.)
        basename = filename(separator_position+1:)
        if (named_angular_output(basename)) &
            error stop "Input/timings filename uses a reserved spin-angular output name"
    end subroutine reject_output_filename

    ! Read directly into the caller-owned string, with its complete argument length.
    subroutine read_argument_text(argument_index, argument_text)
        ! Arguments
        integer, intent(in) :: argument_index
        character(len=:), allocatable, intent(out) :: argument_text

        ! Local declarations
        integer :: argument_length, argument_status
        call get_command_argument(argument_index, length=argument_length, status=argument_status)
        if (argument_status /= 0 .or. argument_length == 0) error stop "Missing command argument"
        allocate(character(len=argument_length) :: argument_text)
        call get_command_argument(argument_index, value=argument_text, status=argument_status)
        if (argument_status /= 0) error stop "Cannot read command argument"
    end subroutine read_argument_text

    subroutine parse_angular_options(options)
        ! Arguments
        use, intrinsic :: iso_fortran_env, only: output_unit
        type(angular_input_options), intent(out) :: options

        ! Local declarations
        integer :: argument_index
        integer :: memory_limit_read_status, parsed_memory_limit_mib
        integer :: reuse_memory_mib
        logical :: input_selected, timings_selected, reuse_selected, reuse_stats_selected, records_selected, &
            & timing_detail_selected
        character(len=:), allocatable :: option_name, reuse_statistics_path
        options%lbl_directory = ""
        options%input_filename = ""
        options%timings_filename = ""
        options%header_filename = ""
        options%records_filename = ""
        input_selected = .false.
        timings_selected = .false.
        reuse_selected = .false.
        reuse_stats_selected = .false.
        records_selected = .false.
        timing_detail_selected = .false.
        reuse_memory_mib = 0
        reuse_statistics_path = ""
        argument_index = 1
        do while (argument_index <= command_argument_count())
            call read_argument_text(argument_index, option_name)
            select case (option_name)
            case ("--csf-descriptors")
                if (input_selected) error stop "Select exactly one CSF input option"
                call read_argument_text(argument_index+1, options%input_filename)
                input_selected = .true.
            case ("--lbl-reuse")
                if (len(options%lbl_directory) > 0) error stop "Duplicate --lbl-reuse"
                call read_argument_text(argument_index+1, options%lbl_directory)
            case ("--save-lbl-source")
                if (options%save_lbl) error stop "Duplicate --save-lbl-source"
                options%save_lbl = .true.
                argument_index = argument_index + 1
                cycle
            case ("--header")
                if (len(options%header_filename) > 0) error stop "Duplicate --header option"
                call read_argument_text(argument_index+1,options%header_filename)
            case ("--timings")
                if (timings_selected) error stop "Duplicate --timings option"
                call read_argument_text(argument_index+1, options%timings_filename)
                timings_selected = .true.
            case ("--presort-records")
                if (records_selected) error stop "Duplicate --presort-records option"
                call read_argument_text(argument_index+1, options%records_filename)
                records_selected = .true.
            case ("--timing-detail")
                if (timing_detail_selected) error stop "Duplicate --timing-detail option"
                timing_detail_selected = .true.
                argument_index = argument_index - 1
            case ("--reuse-stats")
                if (reuse_stats_selected) error stop "Duplicate --reuse-stats option"
                call read_argument_text(argument_index+1, reuse_statistics_path)
                reuse_stats_selected = .true.
            case ("--reuse-cache-mib")
                block
                    ! Local declarations
                    character(len=:), allocatable :: argument_value
                    call read_argument_text(argument_index+1, argument_value)
                    read(argument_value, *, iostat=memory_limit_read_status) parsed_memory_limit_mib
                end block
                if (memory_limit_read_status /= 0) error stop "--reuse-cache-mib requires an integer"
                if (reuse_selected) error stop "Duplicate --reuse-cache-mib option"
                if (parsed_memory_limit_mib < 0 .or. &
                    & parsed_memory_limit_mib > 4096) error stop "--reuse-cache-mib must be in 0..4096"
                reuse_memory_mib = parsed_memory_limit_mib
                reuse_selected = .true.
            case ("--help")
                write (output_unit, "(A)")  "spin-angular [--csf-descriptors FILE] [--header FILE.toml]", &
                    "    [--timings NEW_FILE.csv] [--timing-detail] [--presort-records NEW_FILE.csv]"
                write (output_unit, "(A)") &
                    "--save-lbl-source seals completed outputs.", &
                    "--lbl-reuse DIR reads prepared LBL prefix columns."
                write (output_unit, "(A)")  "Enter a state to read NAME_desc.parquet and write spin-angular.NN."
                write (output_unit, "(A)")  "Serial only: --reuse-cache-mib N [--reuse-stats NEW_FILE.csv]; default 0 (off)."
                stop
            case default
                error stop "Unknown spin-angular option; use --help"
            end select
            argument_index = argument_index + 2
        end do
        call reject_output_filename(options%header_filename)
        call reject_output_filename(options%input_filename)
        call reject_output_filename(options%timings_filename)
        call reject_output_filename(options%records_filename)
        call reject_output_filename(reuse_statistics_path)
        if (len(reuse_statistics_path) > 0) then
            if (reuse_statistics_path == options%input_filename .or. reuse_statistics_path == options%timings_filename) &
                error stop "Reuse statistics must use a separate filename"
        end if
        if (len(options%records_filename) > 0) then
            if (options%records_filename == options%input_filename .or. &
                & options%records_filename == options%header_filename .or. &
                & options%records_filename == options%timings_filename .or. &
                & options%records_filename == reuse_statistics_path) &
                error stop "Presort records must use a separate filename"
        end if
        if (timing_detail_selected .and. len(options%timings_filename) == 0) &
            error stop "--timing-detail requires --timings"
        call configure_angular_reuse(reuse_memory_mib,reuse_statistics_path)
        call open_stage_profile(options%timings_filename, timing_detail_selected)
        call open_angular_record_trace(options%records_filename)
    end subroutine parse_angular_options

    subroutine load_angular_header(options, core_subshell_count, maximum_symmetry_blocks, block_labels)
        ! Arguments
        type(angular_input_options), intent(inout) :: options
        integer, intent(out) :: core_subshell_count
        integer, intent(in) :: maximum_symmetry_blocks
        character(len=8), intent(out) :: block_labels(:)
        call open_descriptor_source(options%descriptors, options%input_filename, maximum_symmetry_blocks,options%header_filename, &
            spin_angular=.true.)
        call install_descriptor_header(options%descriptors, core_subshell_count, block_labels)
    end subroutine load_angular_header

    subroutine load_angular_block(options, core_subshell_count, symmetry_block_index)
        ! Module dependencies
        use orbital_csf_basis, only: csf_subshell_occupations
        use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes

        ! Arguments
        type(angular_input_options), intent(inout) :: options
        integer, intent(in) :: core_subshell_count, symmetry_block_index
        call read_descriptor_block(options%descriptors, symmetry_block_index, csf_subshell_occupations, &
            & csf_subshell_quantum_codes, &
            & csf_angular_codes)
    end subroutine load_angular_block

    subroutine close_angular_input(options)
        ! Arguments
        type(angular_input_options), intent(inout) :: options
        call close_descriptor_source(options%descriptors)
    end subroutine close_angular_input
end module rangular_input
