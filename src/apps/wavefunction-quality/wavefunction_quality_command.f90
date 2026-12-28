! Parse the wavefunction-quality command line, run the inspection and publish its report.
! Exit codes: 0 checks completed, 2 input or identity error, 3 a check could not be completed.
! A report that cannot be written stops with code 1.
module wavefunction_quality_command
    use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit, error_unit
    use run_timer, only: write_version
    use run_report, only: terminal_report, stage_input, stage_checks
    use terminal_output, only: write_line
    use quality_report_format, only: integer_text
    use mixing_snapshot_inspection, only: inspected_mixing_snapshot
    use radial_snapshot_inspection, only: inspected_radial_snapshot
    implicit none (type, external)

    private
    public :: run_wavefunction_quality

    integer, parameter :: exit_ok = 0, exit_input_error = 2, exit_check_unavailable = 3
    integer, parameter :: report_format_version = 1
    character(*), parameter :: program_name = "wavefunction-quality"
    character(*), parameter :: summary_name = "summary.json"
    character(*), parameter :: orbital_name = "orbitals.csv", overlap_name = "overlaps.csv"
    character(*), parameter :: block_name = "blocks.csv", root_name = "roots.csv"

    type :: input_file
        character(:), allocatable :: role, name, path
        logical :: available = .false., hashed_before = .false., hashed_after = .false.
        integer(int64) :: size_bytes = -1
        character(64) :: sha256_before = "", sha256_after = ""
    end type

    ! Overall and per-part outcomes collected before the summary is written.
    type :: inspection_outcome
        character(:), allocatable :: status, pairing_status, pairing_reason
        character(512), allocatable :: messages(:)
        integer :: exit_code = exit_ok
    end type
contains
    integer function run_wavefunction_quality() result(exit_code)
        character(:), allocatable :: mode, state, input_dir, output_dir, problem
        logical :: help_requested

        call parse_arguments(mode, state, input_dir, output_dir, help_requested, problem)
        if (help_requested) then
            call write_usage(output_unit)
            exit_code = exit_ok
            return
        end if
        if (allocated(problem)) then
            call write_line(error_unit, program_name//": "//problem, continuation="  ")
            call write_usage(error_unit)
            exit_code = exit_input_error
            return
        end if
        exit_code = run_inspection(state, input_dir, output_dir)
    end function run_wavefunction_quality

    subroutine write_usage(unit)
        integer, intent(in) :: unit

        write(unit, "(a)") "Usage: wavefunction-quality inspect --state NAME --input-dir DIR --output-dir DIR"
        write(unit, "(a)") "Read DIR/NAME.wfn and DIR/NAME.mix without changing them."
        write(unit, "(a)") "OUTPUT must not exist. It receives orbitals.csv, overlaps.csv,"
        write(unit, "(a)") "blocks.csv, roots.csv and, last, summary.json."
        write(unit, "(a)") "Exit codes: 0 checks completed, 2 input or identity error,"
        write(unit, "(a)") "3 a check could not be completed."
    end subroutine write_usage

    subroutine parse_arguments(mode, state, input_dir, output_dir, help_requested, problem)
        character(:), allocatable, intent(out) :: mode, state, input_dir, output_dir, problem
        logical, intent(out) :: help_requested
        character(:), allocatable :: option
        integer :: position, argument_count

        help_requested = .false.
        mode = ""
        state = ""
        input_dir = ""
        output_dir = ""
        argument_count = command_argument_count()
        if (argument_count == 0) then
            problem = "missing mode"
            return
        end if
        mode = command_argument(1)
        if (mode == "-h" .or. mode == "--help") then
            help_requested = .true.
            return
        end if
        if (mode /= "inspect") then
            problem = "unsupported mode '"//mode//"'; only inspect is available"
            return
        end if
        position = 2
        do while (position <= argument_count)
            option = command_argument(position)
            if (option == "-h" .or. option == "--help") then
                help_requested = .true.
                return
            end if
            if (position == argument_count) then
                problem = "missing value after "//option
                return
            end if
            select case (option)
            case ("--state")
                state = command_argument(position+1)
            case ("--input-dir")
                input_dir = command_argument(position+1)
            case ("--output-dir")
                output_dir = command_argument(position+1)
            case default
                problem = "unknown option "//option
                return
            end select
            position = position + 2
        end do
        if (len(state) == 0 .or. len(input_dir) == 0 .or. len(output_dir) == 0) then
            problem = "inspect requires --state, --input-dir and --output-dir"
        else if (index(state, "/") > 0 .or. state == "." .or. state == "..") then
            problem = "--state names a file stem inside --input-dir, not a path"
        end if
    end subroutine parse_arguments

    function command_argument(position) result(value)
        integer, intent(in) :: position
        character(:), allocatable :: value
        integer :: length, status

        call get_command_argument(position, length=length, status=status)
        allocate(character(length) :: value)
        if (length > 0) call get_command_argument(position, value, status=status)
    end function command_argument

    integer function run_inspection(state, input_dir, output_dir) result(exit_code)
        use mixing_snapshot_inspection, only: inspect_mixing_snapshot
        use posix_services, only: make_directory
        use input_error_handling, only: set_file_error_reporter
        use radial_snapshot_inspection, only: inspect_radial_snapshot
        character(*), intent(in) :: state, input_dir, output_dir
        type(input_file) :: inputs(2)
        type(inspected_radial_snapshot) :: wavefunction
        type(inspected_mixing_snapshot) :: mixing
        type(inspection_outcome) :: outcome
        type(terminal_report) :: report
        logical :: exists
        integer :: input_index, directory_status
        integer(int64) :: start_ticks, end_ticks, tick_rate

        call system_clock(start_ticks, tick_rate)
        inquire(file=input_dir, exist=exists)
        if (.not. exists) then
            call write_line(error_unit, program_name//": Error [Input] "// &
                "input directory does not exist: "//input_dir, continuation="  ")
            exit_code = exit_input_error
            return
        end if
        inquire(file=output_dir, exist=exists)
        if (exists) then
            call write_line(error_unit, program_name//": Error [Input] "// &
                "output directory already exists: "//output_dir, continuation="  ")
            exit_code = exit_input_error
            return
        end if
        inputs(1) = describe_input("wavefunction", state//".wfn", input_dir)
        inputs(2) = describe_input("mixing", state//".mix", input_dir)
        if (.not. any(inputs%available)) then
            call write_line(error_unit, program_name//": Error [Input] "// &
                "neither "//state//".wfn nor "//state//".mix exists in "//input_dir, continuation="  ")
            exit_code = exit_input_error
            return
        end if
        call make_directory(output_dir, directory_status)
        inquire(file=output_dir, exist=exists)
        if (directory_status /= 0 .or. .not. exists) then
            call write_line(error_unit, program_name//": Error [Input] "// &
                "cannot create output directory: "//output_dir, continuation="  ")
            exit_code = exit_input_error
            return
        end if

        write(output_unit, "(a,/)") program_name
        call write_version(output_unit)
        write(output_unit, "(a)") "    Inspect saved radial orbitals and mixing coefficients."
        call report%stage(stage_input)
        call report%field("State", state)
        call report%field("Input directory", input_dir)
        call report%field("Output directory", output_dir)
        call report%stage(stage_checks)
        do input_index = 1, size(inputs)
            if (inputs(input_index)%available) call hash_input(inputs(input_index), .true.)
        end do
        if (inputs(1)%available) call inspect_radial_snapshot(inputs(1)%path, wavefunction)
        if (inputs(2)%available) call inspect_mixing_snapshot(inputs(2)%path, mixing)
        call set_file_error_reporter(report_write_error)
        call write_tables(output_dir, inputs, wavefunction, mixing)
        do input_index = 1, size(inputs)
            if (inputs(input_index)%available) call hash_input(inputs(input_index), .false.)
        end do
        call assess_outcome(inputs, wavefunction, mixing, outcome)
        call system_clock(end_ticks)
        call write_summary(join_path(output_dir, summary_name), state, input_dir, output_dir, inputs, wavefunction, &
            mixing, outcome, real(end_ticks-start_ticks, real64)/real(max(tick_rate,1_int64), real64))
        call set_file_error_reporter()
        call report_to_terminal(report, output_dir, inputs, wavefunction, mixing, outcome)
        exit_code = outcome%exit_code
    end function run_inspection

    subroutine report_write_error(operation, status, message)
        character(*), intent(in) :: operation, message
        integer, intent(in) :: status

        call write_line(error_unit, program_name//": Error [Output] "//trim(operation)//", iostat="// &
            integer_text(status)//" "//trim(message), continuation="  ")
    end subroutine

    function describe_input(role, name, directory) result(input)
        character(*), intent(in) :: role, name, directory
        type(input_file) :: input

        input%role = role
        input%name = name
        input%path = join_path(directory, name)
        inquire(file=input%path, exist=input%available)
        if (input%available) inquire(file=input%path, size=input%size_bytes)
    end function describe_input

    function join_path(directory, name) result(path)
        character(*), intent(in) :: directory, name
        character(:), allocatable :: path

        if (directory(len(directory):len(directory)) == "/") then
            path = directory//name
        else
            path = directory//"/"//name
        end if
    end function join_path

    subroutine hash_input(input, before)
        use, intrinsic :: iso_c_binding, only: c_null_char
        use state_file_services, only: file_sha256
        type(input_file), intent(inout) :: input
        logical, intent(in) :: before
        character(64) :: digest

        if (file_sha256(input%path//c_null_char, digest) /= 0) return
        if (before) then
            input%sha256_before = digest
            input%hashed_before = .true.
        else
            input%sha256_after = digest
            input%hashed_after = .true.
        end if
    end subroutine hash_input

    subroutine write_tables(output_dir, inputs, wavefunction, mixing)
        use inspect_report_tables, only: write_orbital_table, write_overlap_table, write_block_table, write_root_table
        character(*), intent(in) :: output_dir
        type(input_file), intent(in) :: inputs(:)
        type(inspected_radial_snapshot), intent(inout) :: wavefunction
        type(inspected_mixing_snapshot), intent(inout) :: mixing

        ! Absent inputs still produce header-only tables, so every report has the same files.
        if (.not. inputs(1)%available) allocate(wavefunction%orbitals(0), wavefunction%overlaps(0))
        if (.not. inputs(2)%available) allocate(mixing%blocks(0), mixing%roots(0))
        call write_orbital_table(join_path(output_dir, orbital_name), wavefunction)
        call write_overlap_table(join_path(output_dir, overlap_name), wavefunction)
        call write_block_table(join_path(output_dir, block_name), mixing)
        call write_root_table(join_path(output_dir, root_name), mixing)
    end subroutine write_tables

    ! Input errors take precedence over incomplete checks. Missing companion files are not errors.
    subroutine assess_outcome(inputs, wavefunction, mixing, outcome)
        type(input_file), intent(in) :: inputs(:)
        type(inspected_radial_snapshot), intent(in) :: wavefunction
        type(inspected_mixing_snapshot), intent(in) :: mixing
        type(inspection_outcome), intent(out) :: outcome
        integer :: input_index

        outcome%status = "ok"
        allocate(outcome%messages(0))
        do input_index = 1, size(inputs)
            if (.not. inputs(input_index)%available) cycle
            if (.not. (inputs(input_index)%hashed_before .and. inputs(input_index)%hashed_after)) then
                call add_message(outcome, "invalid_input", "cannot hash "//inputs(input_index)%name)
            else if (inputs(input_index)%sha256_before /= inputs(input_index)%sha256_after) then
                call add_message(outcome, "invalid_input", inputs(input_index)%name//" changed during the evaluation")
            end if
        end do
        if (inputs(1)%available .and. wavefunction%status /= "ok") &
            call add_message(outcome, wavefunction%status, inputs(1)%name//": "//wavefunction%reason)
        if (inputs(2)%available .and. mixing%status /= "ok") &
            call add_message(outcome, mixing%status, inputs(2)%name//": "//mixing%reason)
        outcome%pairing_status = "not_applicable"
        outcome%pairing_reason = "only one of the two state files is present"
        if (inputs(1)%available .and. inputs(2)%available) then
            if (wavefunction%orbital_count > 0 .and. mixing%orbital_count > 0 .and. &
                wavefunction%orbital_count /= mixing%orbital_count) then
                outcome%pairing_status = "invalid_input"
                outcome%pairing_reason = "orbital counts differ between the two files"
                call add_message(outcome, "invalid_input", outcome%pairing_reason)
            else
                outcome%pairing_status = "unverified_pair"
                outcome%pairing_reason = "without a snapshot manifest the files are not proven to come from one SCF round"
            end if
        end if
    end subroutine assess_outcome

    subroutine add_message(outcome, status, text)
        type(inspection_outcome), intent(inout) :: outcome
        character(*), intent(in) :: status, text
        character(512) :: message

        message = text
        outcome%messages = [outcome%messages, message]
        if (status == "invalid_input") then
            outcome%status = "invalid_input"
            outcome%exit_code = exit_input_error
        else if (outcome%status == "ok") then
            outcome%status = "unavailable"
            outcome%exit_code = exit_check_unavailable
        end if
    end subroutine add_message

    subroutine write_summary(path, state, input_dir, output_dir, inputs, wavefunction, mixing, outcome, elapsed_seconds)
        use, intrinsic :: iso_fortran_env, only: compiler_version
        use input_error_handling, only: fail_file_io
        use posix_services, only: open_receipt, publish_receipt
        use quality_report_format, only: json_document, json_start, json_member, json_open, json_close, json_string, &
            json_integer, json_logical, json_real
        character(*), intent(in) :: path, state, input_dir, output_dir
        type(input_file), intent(in) :: inputs(:)
        type(inspected_radial_snapshot), intent(in) :: wavefunction
        type(inspected_mixing_snapshot), intent(in) :: mixing
        type(inspection_outcome), intent(in) :: outcome
        real(real64), intent(in) :: elapsed_seconds
        type(json_document) :: document
        character(:), allocatable :: staging_path
        character(512) :: message
        integer :: unit, io_status, input_index, message_index

        call json_start(document)
        call json_member(document, "format", json_string("relatom-wavefunction-quality"))
        call json_member(document, "format_version", json_integer(report_format_version))
        call json_member(document, "mode", json_string("inspect"))
        call json_member(document, "status", json_string(outcome%status))
        call json_member(document, "exit_code", json_integer(outcome%exit_code))
        call json_member(document, "evaluation_complete", json_logical(.true.))
        call json_open(document, "messages", "[")
        do message_index = 1, size(outcome%messages)
            call json_member(document, "", json_string(trim(outcome%messages(message_index))))
        end do
        call json_close(document, "]")
        call json_open(document, "program", "{")
        call json_member(document, "name", json_string(program_name))
        call json_member(document, "backend", json_string("serial"))
        call json_member(document, "compiler", json_string(compiler_version()))
        call json_member(document, "revision", "null")
        call json_close(document, "}")
        call json_open(document, "arguments", "{")
        call json_member(document, "state", json_string(state))
        call json_member(document, "input_dir", json_string(input_dir))
        call json_member(document, "output_dir", json_string(output_dir))
        call json_close(document, "}")
        call json_open(document, "inputs", "[")
        do input_index = 1, size(inputs)
            associate(input => inputs(input_index))
                call json_open(document, "", "{")
                call json_member(document, "role", json_string(input%role))
                call json_member(document, "file", json_string(input%name))
                call json_member(document, "present", json_logical(input%available))
                call json_member(document, "size_bytes", json_integer(input%size_bytes))
                call json_member(document, "sha256_before", optional_digest(input%hashed_before, input%sha256_before))
                call json_member(document, "sha256_after", optional_digest(input%hashed_after, input%sha256_after))
                call json_member(document, "unchanged", json_logical(input%available .and. input%hashed_before .and. &
                    input%hashed_after .and. input%sha256_before == input%sha256_after))
                call json_close(document, "}")
            end associate
        end do
        call json_close(document, "]")
        call json_open(document, "pairing", "{")
        call json_member(document, "status", json_string(outcome%pairing_status))
        call json_member(document, "reason", json_string(outcome%pairing_reason))
        call json_close(document, "}")
        call add_wavefunction_summary(document, inputs(1)%available, wavefunction)
        call add_mixing_summary(document, inputs(2)%available, mixing)
        call json_open(document, "resources", "{")
        call json_member(document, "elapsed_seconds", json_real(elapsed_seconds))
        call json_member(document, "peak_rss_kib", json_integer(peak_resident_kib()))
        call json_close(document, "}")
        call json_close(document, "}")

        ! The summary is the completion record, so it appears only after it is complete.
        call open_receipt(unit, path, staging_path)
        write(unit, "(a)", iostat=io_status, iomsg=message) document%text
        if (io_status /= 0) call fail_file_io("Writing "//staging_path, io_status, message)
        call publish_receipt(unit, staging_path, path)
    end subroutine write_summary

    function optional_digest(available, digest) result(text)
        use quality_report_format, only: json_string
        logical, intent(in) :: available
        character(*), intent(in) :: digest
        character(:), allocatable :: text

        if (available) then
            text = json_string(digest)
        else
            text = "null"
        end if
    end function optional_digest

    subroutine add_wavefunction_summary(document, found, wavefunction)
        use quality_report_format, only: json_document, json_member, json_open, json_close, json_string, json_integer, &
            json_real, json_logical
        use radial_snapshot_inspection, only: node_extremum_cutoff
        type(json_document), intent(inout) :: document
        logical, intent(in) :: found
        type(inspected_radial_snapshot), intent(in) :: wavefunction
        integer :: orbital_index, pair_index, worst_orbital, worst_pair
        real(real64) :: worst_norm, worst_overlap

        call json_open(document, "wavefunction", "{")
        if (.not. found) then
            call json_member(document, "status", json_string("unavailable"))
            call json_member(document, "reason", json_string("input file not found"))
            call json_close(document, "}")
            return
        end if
        call json_member(document, "status", json_string(wavefunction%status))
        call json_member(document, "reason", nullable_text(wavefunction%reason))
        call json_member(document, "orbital_count", json_integer(wavefunction%orbital_count))
        call json_member(document, "row_count", json_integer(wavefunction%row_count))
        call json_member(document, "invalid_orbital_count", json_integer(wavefunction%invalid_orbital_count))
        call json_open(document, "grid", "{")
        if (.not. wavefunction%grid_valid) then
            call json_member(document, "status", json_string("invalid_input"))
            call json_member(document, "reason", nullable_text(wavefunction%grid_reason))
        else if (wavefunction%grid%verified) then
            call json_member(document, "status", json_string("verified"))
            call json_member(document, "family", json_string(wavefunction%grid%family))
            call json_member(document, "nuclear_charge", json_real(wavefunction%grid%nuclear_charge))
            call json_member(document, "radial_grid_scale_bohr", json_real(wavefunction%grid%radial_grid_scale))
            call json_member(document, "transformed_grid_step", json_real(wavefunction%grid%transformed_grid_step))
            call json_member(document, "asymptotic_grid_step_bohr", json_real(wavefunction%grid%asymptotic_grid_step))
            call json_member(document, "radial_point_count", json_integer(wavefunction%grid%radial_point_count))
        else
            call json_member(document, "status", json_string("unverified"))
            call json_member(document, "reason", nullable_text(wavefunction%grid%reason))
        end if
        call json_close(document, "}")
        call json_member(document, "integration_method", json_string(wavefunction%integration_method))
        call json_open(document, "nodes", "{")
        call json_member(document, "method", json_string("count_radial_nodes"))
        call json_member(document, "relative_extremum_cutoff", json_real(node_extremum_cutoff))
        call json_member(document, "working_tolerance", json_real(wavefunction%node_working_tolerance))
        call json_close(document, "}")
        worst_orbital = 0
        worst_norm = 0.0_real64
        do orbital_index = 1, wavefunction%orbital_count
            if (.not. wavefunction%orbitals(orbital_index)%integrals_available) cycle
            if (worst_orbital == 0 .or. abs(wavefunction%orbitals(orbital_index)%norm_minus_one) > worst_norm) then
                worst_orbital = orbital_index
                worst_norm = abs(wavefunction%orbitals(orbital_index)%norm_minus_one)
            end if
        end do
        call json_open(document, "max_norm_error", "{")
        if (worst_orbital > 0) then
            call json_member(document, "value", json_real(worst_norm))
            call json_member(document, "orbital_index", json_integer(worst_orbital))
            call json_member(document, "orbital", json_string(wavefunction%orbitals(worst_orbital)%label))
        else
            call json_member(document, "value", "null")
        end if
        call json_close(document, "}")
        worst_pair = 0
        worst_overlap = 0.0_real64
        do pair_index = 1, size(wavefunction%overlaps)
            if (worst_pair == 0 .or. abs(wavefunction%overlaps(pair_index)%overlap) > worst_overlap) then
                worst_pair = pair_index
                worst_overlap = abs(wavefunction%overlaps(pair_index)%overlap)
            end if
        end do
        call json_open(document, "max_same_kappa_overlap", "{")
        if (worst_pair > 0) then
            associate(pair => wavefunction%overlaps(worst_pair))
                call json_member(document, "value", json_real(worst_overlap))
                call json_member(document, "first_index", json_integer(pair%first))
                call json_member(document, "second_index", json_integer(pair%second))
                call json_member(document, "first", json_string(wavefunction%orbitals(pair%first)%label))
                call json_member(document, "second", json_string(wavefunction%orbitals(pair%second)%label))
            end associate
        else
            call json_member(document, "value", "null")
        end if
        call json_close(document, "}")
        call json_member(document, "pair_classes", json_string("unavailable"))
        call json_member(document, "fixed_orbitals_known", json_logical(.false.))
        call json_close(document, "}")
    end subroutine add_wavefunction_summary

    subroutine add_mixing_summary(document, found, mixing)
        use quality_report_format, only: json_document, json_member, json_open, json_close, json_string, json_integer, &
            json_real
        type(json_document), intent(inout) :: document
        logical, intent(in) :: found
        type(inspected_mixing_snapshot), intent(in) :: mixing
        integer :: block_index, level_index, worst_block, worst_level
        real(real64) :: worst_gram, worst_norm

        call json_open(document, "mixing", "{")
        if (.not. found) then
            call json_member(document, "status", json_string("unavailable"))
            call json_member(document, "reason", json_string("input file not found"))
            call json_close(document, "}")
            return
        end if
        call json_member(document, "status", json_string(mixing%status))
        call json_member(document, "reason", nullable_text(mixing%reason))
        call json_member(document, "electron_count", json_integer(mixing%electron_count))
        call json_member(document, "orbital_count", json_integer(mixing%orbital_count))
        call json_member(document, "block_count", json_integer(mixing%block_count))
        call json_member(document, "csf_count", json_integer(mixing%csf_count))
        call json_member(document, "level_count", json_integer(mixing%level_count))
        call json_member(document, "coefficient_count", json_integer(mixing%coefficient_count))
        if (len_trim(mixing%basis_id) == 64) then
            call json_member(document, "basis_sha256", json_string(mixing%basis_id))
        else
            call json_member(document, "basis_sha256", "null")
        end if
        call json_open(document, "block_shift", "{")
        call json_member(document, "status", json_string("unavailable"))
        call json_member(document, "reason", json_string("CSF--MIX stores absolute energies without block shifts"))
        call json_close(document, "}")
        worst_block = 0
        worst_gram = 0.0_real64
        do block_index = 1, size(mixing%blocks)
            if (.not. mixing%blocks(block_index)%gram_available) cycle
            if (worst_block == 0 .or. mixing%blocks(block_index)%gram_max_error > worst_gram) then
                worst_block = block_index
                worst_gram = mixing%blocks(block_index)%gram_max_error
            end if
        end do
        call json_open(document, "max_gram_error", "{")
        if (worst_block > 0) then
            call json_member(document, "value", json_real(worst_gram))
            call json_member(document, "block_index", json_integer(worst_block))
            call json_member(document, "row_level", json_integer(mixing%blocks(worst_block)%gram_row))
            call json_member(document, "column_level", json_integer(mixing%blocks(worst_block)%gram_column))
        else
            call json_member(document, "value", "null")
        end if
        call json_close(document, "}")
        worst_level = 0
        worst_norm = 0.0_real64
        do level_index = 1, size(mixing%roots)
            if (.not. mixing%roots(level_index)%coefficients_available) cycle
            if (worst_level == 0 .or. abs(mixing%roots(level_index)%norm - 1.0_real64) > worst_norm) then
                worst_level = level_index
                worst_norm = abs(mixing%roots(level_index)%norm - 1.0_real64)
            end if
        end do
        call json_open(document, "max_norm_error", "{")
        if (worst_level > 0) then
            call json_member(document, "value", json_real(worst_norm))
            call json_member(document, "global_level", json_integer(worst_level))
        else
            call json_member(document, "value", "null")
        end if
        call json_close(document, "}")
        call json_close(document, "}")
    end subroutine add_mixing_summary

    function nullable_text(text) result(value)
        use quality_report_format, only: json_string
        character(*), intent(in) :: text
        character(:), allocatable :: value

        if (len(text) == 0) then
            value = "null"
        else
            value = json_string(text)
        end if
    end function nullable_text

    ! Linux reports the peak resident set in /proc/self/status. Other systems give -1.
    integer(int64) function peak_resident_kib() result(kib)
        character(256) :: line
        integer :: unit, io_status, close_status

        kib = -1
        open(newunit=unit, file="/proc/self/status", action="read", status="old", iostat=io_status)
        if (io_status /= 0) return
        do
            read(unit, "(a)", iostat=io_status) line
            if (io_status /= 0) exit
            if (line(1:6) /= "VmHWM:") cycle
            read(line(7:), *, iostat=io_status) kib
            if (io_status /= 0) kib = -1
            exit
        end do
        close(unit, iostat=close_status)
    end function peak_resident_kib

    subroutine report_to_terminal(report, output_dir, inputs, wavefunction, mixing, outcome)
        type(terminal_report), intent(inout) :: report
        type(input_file), intent(in) :: inputs(:)
        character(*), intent(in) :: output_dir
        type(inspected_radial_snapshot), intent(in) :: wavefunction
        type(inspected_mixing_snapshot), intent(in) :: mixing
        type(inspection_outcome), intent(in) :: outcome
        integer :: message_index

        if (inputs(1)%available) then
            call report%field("Wavefunction", inputs(1)%name//"  "//wavefunction%status//"  "// &
                integer_text(wavefunction%orbital_count)//" orbitals, "//wavefunction%integration_method)
        else
            call report%field("Wavefunction", "Not supplied")
        end if
        if (inputs(2)%available) then
            call report%field("Mixing", inputs(2)%name//"  "//mixing%status//"  "// &
                integer_text(mixing%block_count)//" blocks, "//integer_text(mixing%level_count)//" levels")
        else
            call report%field("Mixing", "Not supplied")
        end if
        call report%field("Pairing", outcome%pairing_status)
        call report%result(program_name//" inspect: "//outcome%status//" (exit "//integer_text(outcome%exit_code)//")")
        do message_index = 1, size(outcome%messages)
            call report%result("  "//trim(outcome%messages(message_index)))
        end do
        ! The summary has been published and the four tables have all been closed.
        call report%output("Directory", output_dir)
        call report%output("Summary", join_path(output_dir, summary_name))
        call report%output("Orbitals", join_path(output_dir, orbital_name))
        call report%output("Overlaps", join_path(output_dir, overlap_name))
        call report%output("Blocks", join_path(output_dir, block_name))
        call report%output("Roots", join_path(output_dir, root_name))
    end subroutine report_to_terminal
end module wavefunction_quality_command
