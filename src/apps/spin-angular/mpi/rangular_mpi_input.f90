! Parse descriptor and diagnostic options for the MPI angular-coefficient generator.
! Rank zero owns the descriptor stream; all ranks retain the ordinary CSF arrays.
module rangular_mpi_input
    ! Module dependencies
    use calculation_state_files, only: mpi_rank_label, named_angular_output
    use mpi_csf_collectives, only: require_collective_success
    use mpi_shared_csf_descriptors, only: publish_shared_csf
    use mpi_state, only: mpi_allreduce, mpi_max, mpi_abort
    use mpi_state, only: mpi_rank, mpi_bcast, mpi_integer, mpi_integer1, mpi_character, mpi_comm_world
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_principal_n, orbital_kappa, &
        orbital_l, orbital_two_j, orbital_symmetry_labels
    use csf_quantum_queries, only: shared_csf_occupations, shared_csf_subshell_codes, shared_csf_angular_codes
    use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block
    use atomic_calculation_state, only: electron_count
    use csf_descriptor_reader, only: descriptor_source, open_descriptor_source, install_descriptor_header, &
        read_descriptor_block, close_descriptor_source
    use angular_record_trace, only: open_angular_record_trace
    use rangular_profile, only: open_stage_profile
    implicit none (type, external)

    ! Module interface
    private
    public :: csv_template
    public :: mpi_angular_input_options, parse_mpi_angular_options, open_mpi_angular_profile, &
        open_mpi_angular_record_trace
    public :: load_mpi_angular_header, load_mpi_angular_block, close_mpi_angular_input

    ! Derived types
    type :: mpi_angular_input_options
        ! Components
        character(len=:), allocatable :: input_filename, timings_filename, header_filename, records_filename
        logical :: timing_detail = .false.
        type(descriptor_source) :: descriptors
    end type mpi_angular_input_options
contains

    subroutine read_argument_text(argument_index, argument_text)
        ! Arguments
        integer, intent(in) :: argument_index
        character(len=:), allocatable, intent(out) :: argument_text

        ! Local declarations
        integer :: argument_length, argument_status
        call get_command_argument(argument_index, length=argument_length, status=argument_status)
        if (argument_status /= 0 .or. argument_length == 0) error stop "Missing rangular_mpi argument"
        allocate(character(len=argument_length) :: argument_text)
        call get_command_argument(argument_index, value=argument_text, status=argument_status)
        if (argument_status /= 0) error stop "Cannot read rangular_mpi argument"
    end subroutine read_argument_text

    subroutine reject_reserved_filename(filename)
        ! Arguments
        character(len=*), intent(in) :: filename

        ! Local declarations
        character(len=:), allocatable :: basename
        integer :: separator_position
        separator_position = scan(filename, "/\", back=.true.)
        basename = filename(separator_position+1:)
        if (named_angular_output(basename)) &
            error stop "Input/timings filename uses a reserved spin-angular_mpi output name"
    end subroutine reject_reserved_filename

    subroutine parse_mpi_angular_options(options)
        use mpi_utilities, only: show_mpi_help_and_stop
        use terminal_output, only: terminal_columns

        ! Arguments
        type(mpi_angular_input_options), intent(out) :: options

        ! Local declarations
        integer :: argument_index
        logical :: input_selected, timings_selected, records_selected, timing_detail_selected
        character(len=:), allocatable :: option_name
        options%input_filename = ""
        options%timings_filename = ""
        options%header_filename = ""
        options%records_filename = ""
        input_selected = .false.
        timings_selected = .false.
        records_selected = .false.
        timing_detail_selected = .false.
        argument_index = 1
        do while (argument_index <= command_argument_count())
            call read_argument_text(argument_index,option_name)
            select case (option_name)
            case ("--csf-descriptors")
                if (input_selected) error stop "Select exactly one CSF input option"
                call read_argument_text(argument_index+1,options%input_filename)
                input_selected = .true.
            case ("--header")
                if (len(options%header_filename) > 0) error stop "Duplicate --header option"
                call read_argument_text(argument_index+1,options%header_filename)
            case ("--timings")
                if (timings_selected) error stop "Duplicate --timings option"
                call read_argument_text(argument_index+1,options%timings_filename)
                timings_selected = .true.
            case ("--presort-records")
                if (records_selected) error stop "Duplicate --presort-records option"
                call read_argument_text(argument_index+1, options%records_filename)
                records_selected = .true.
            case ("--timing-detail")
                if (timing_detail_selected) error stop "Duplicate --timing-detail option"
                timing_detail_selected = .true.
                argument_index = argument_index - 1
            case ("--save-lbl-source","--lbl-reuse")
                error stop "Removed LBL option. Use the previous-layer y/n prompt for full MPI calculations."
            case ("--help")
                call show_mpi_help_and_stop([character(terminal_columns) :: &
                    "spin-angular_mpi [--csf-descriptors FILE] [--header FILE.toml]", &
                    "    [--timings NEW_FILE.csv] [--timing-detail] [--presort-records NEW_FILE.csv]", &
                    "Enter a state to read NAME_desc.parquet in the MPI serial I/O directory.", &
                    "Rank 0 reads CSFs. Each rank writes mpi_RRR.spin-angular under its scratch root.", &
                    "Timings: NEW_FILE.rank000.csv, etc. Relative paths use each rank directory."])
            case default
                error stop "Unknown spin-angular_mpi option; use --help"
            end select
            argument_index = argument_index + 2
        end do
        call reject_reserved_filename(options%header_filename)
        call reject_reserved_filename(options%input_filename)
        call reject_reserved_filename(options%timings_filename)
        call reject_reserved_filename(options%records_filename)
        options%timing_detail = timing_detail_selected
        if (timing_detail_selected .and. len(options%timings_filename) == 0) &
            error stop "--timing-detail requires --timings"
        if (len(options%records_filename) > 0) then
            if (options%records_filename == options%input_filename .or. &
                & options%records_filename == options%header_filename .or. &
                & options%records_filename == options%timings_filename) &
                error stop "Presort records must use a separate filename"
        end if
    end subroutine parse_mpi_angular_options

    ! Use the same suffix and directory rules for opened files and report templates.
    function rank_csv_path(filename, rank_label) result(path)
        character(*), intent(in) :: filename, rank_label
        character(:), allocatable :: path
        integer :: last

        path = ""
        last = len(filename)
        if (last == 0) return
        if (last >= 4) then
            if (filename(last-3:) == ".csv") last = last-4
        end if
        path = filename(:last)//".rank"//rank_label//".csv"
    end function

    function csv_template(filename) result(path)
        character(*), intent(in) :: filename
        character(:), allocatable :: path

        path = rank_csv_path(filename, "<rank>")
        if (path /= "" .and. index(path, "/") /= 1) path = "<scratch>/<rank>/"//path
    end function

    subroutine open_mpi_angular_profile(options)
        type(mpi_angular_input_options), intent(in) :: options

        if (len(options%timings_filename) == 0) return
        call open_stage_profile(rank_csv_path(options%timings_filename, mpi_rank_label(mpi_rank)), options%timing_detail)
    end subroutine

    subroutine open_mpi_angular_record_trace(options)
        type(mpi_angular_input_options), intent(in) :: options

        if (len(options%records_filename) == 0) return
        call open_angular_record_trace(rank_csv_path(options%records_filename, mpi_rank_label(mpi_rank)))
    end subroutine

    subroutine load_mpi_angular_header(options, permanent_io_directory, core_subshell_count, maximum_symmetry_blocks, block_labels)
        ! Arguments
        type(mpi_angular_input_options), intent(inout) :: options
        character(len=*), intent(in) :: permanent_io_directory
        integer, intent(out) :: core_subshell_count
        integer, intent(in) :: maximum_symmetry_blocks
        character(len=8), intent(out) :: block_labels(:)

        ! Local declarations
        character(len=:), allocatable :: input_path, header_path
        integer :: mpi_status, allocation_status, input_status
        header_path = options%header_filename
        if (mpi_rank == 0 .and. len(header_path) > 0) then
            if (header_path(1:1) /= "/") header_path = trim(permanent_io_directory)//"/"//header_path
        end if
        input_path = options%input_filename
        if (mpi_rank == 0 .and. input_path(1:1) /= "/") input_path = trim(permanent_io_directory)//"/"//input_path
        input_status = 0
        if (mpi_rank == 0) then
            options%input_filename = input_path
            options%header_filename = header_path
            call open_descriptor_source(options%descriptors,input_path,maximum_symmetry_blocks,header_path,status=input_status, &
                spin_angular=.true.)
            if (input_status == 0) call install_descriptor_header(options%descriptors,core_subshell_count,block_labels,input_status)
        end if
        call require_collective_success(input_status)
        allocation_status = 0
        call mpi_bcast(symmetry_block_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(csf_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        if (mpi_rank /= 0) then
            allocate(csf_counts_by_block(symmetry_block_count+1),stat=allocation_status)

            block_labels = ""
        end if
        call require_collective_success(allocation_status)
        call mpi_bcast(csf_counts_by_block,symmetry_block_count+1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(block_labels,8*symmetry_block_count,mpi_character,0,mpi_comm_world,mpi_status)
        call mpi_bcast(core_subshell_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(electron_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_count,1,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_principal_n,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_kappa,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_l,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_two_j,orbital_count,mpi_integer,0,mpi_comm_world,mpi_status)
        call mpi_bcast(orbital_symmetry_labels,2*orbital_count,mpi_character,0,mpi_comm_world,mpi_status)
    end subroutine load_mpi_angular_header

    subroutine load_mpi_angular_block(options, core_subshell_count, symmetry_block_index)
        ! Arguments
        type(mpi_angular_input_options), intent(inout) :: options
        integer, intent(in) :: core_subshell_count, symmetry_block_index

        ! Local declarations
        integer :: input_status
        input_status = 0
        ! Plan 0024 [block-entry] Only rank zero decodes the descriptor batches into the shared arrays.
        ! Peers can wait in the status allreduce before the window is published to local readers.
        if (mpi_rank == 0) then
            associate(occupations => shared_csf_occupations, subshell_codes => shared_csf_subshell_codes, &
                angular_codes => shared_csf_angular_codes)
                call read_descriptor_block(options%descriptors,symmetry_block_index, &
                    occupations,subshell_codes,angular_codes,input_status)
            end associate
        end if
        call require_collective_success(input_status)
        call publish_shared_csf()
    end subroutine load_mpi_angular_block

    subroutine close_mpi_angular_input(options)
        ! Arguments
        type(mpi_angular_input_options), intent(inout) :: options
        if (mpi_rank /= 0) return
        call close_descriptor_source(options%descriptors)
    end subroutine close_mpi_angular_input
end module rangular_mpi_input
