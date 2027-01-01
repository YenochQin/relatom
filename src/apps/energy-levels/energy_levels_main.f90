! Merge MCDHF or CI levels into an energy table with optional LSJ labels.
program energy_levels_main
    ! Module dependencies
    use terminal_output, only: terminal_columns
    use run_report, only: terminal_report, stage_input, stage_results, stage_output
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: iostat_end, output_unit, real64
    use mixing_file_format, only: mixing_file, open_mixing_input, next_mixing_block, read_mixing_levels
    use energy_input, only: read_state_entry, resolve_mixing_file
    use calculation_state_files, only: lsj_label_path
    use run_timer, only: write_run_startup, write_timestamp
    use program_banners, only: energy_levels_startup
    implicit none (type, external)

    real(real64), parameter :: rydberg_wavenumber_cm = 109737.31568508_real64
    real(real64), parameter :: hartree_to_wavenumber_cm = 2.0_real64*rydberg_wavenumber_cm
    real(real64), parameter :: label_energy_tolerance_hartree = 1.0e-8_real64
    character(len=*), parameter :: usage = 'Usage: energy-levels [--output FILE] [file1.mix file2.cimix ...]'
    integer, parameter :: lsj_label_start_column = 37, lsj_label_width = 164 ! jj2lsj_omp LSJ label layout

    ! Derived types
    type :: level
        ! Components
        integer :: root_position_in_symmetry_block
        real(real64) :: energy_hartree
        character(len=12) :: total_j_text
        character :: parity_symbol
        character(len=lsj_label_width) :: leading_lsj_label = ''
    end type level

    ! Derived types
    type :: symmetry_block
        ! Components
        integer :: first_level_index = 0, block_level_count = 0
    end type symmetry_block

    ! Keep only the summary while the user can still supply additional mixing files.
    type :: input_summary
        character(:), allocatable :: path, labels
        integer :: blocks, csfs, orbitals, electrons
    end type
    type(terminal_report) :: report
    type(input_summary), allocatable :: summaries(:)
    integer :: summary_count

    type(level), allocatable :: merged_levels(:)
    character(len=:), allocatable :: mixing_path_input, mixing_paths(:), output_path, input_files(:)
    character(len=512) :: output_message
    integer :: file_index, file_count, input_read_status, merged_level_count, table_unit, output_status
    logical :: include_configuration_column, output_exists

    call read_command_line(mixing_paths, file_count, output_path)
    ! Keep an existing destination connected without truncating it. Check each resolved
    ! input against that unit, and never reopen the path after interactive input.
    table_unit = output_unit
    if (allocated(output_path)) then
        inquire (file=output_path, exist=output_exists, iostat=output_status, iomsg=output_message)
        if (output_status /= 0) call fail(output_path, trim(output_message), stage_output)
        if (output_exists) call open_table('old')
    end if
    if (file_count == 0) then
        call write_run_startup (output_unit, "energy-levels", startup=energy_levels_startup)
    else
        allocate(character(max(len(energy_levels_startup%inputs), 18+len(mixing_paths))) :: input_files(file_count+1))
        do file_index = 1, file_count
            input_files(file_index) = "Mixing            "//trim(mixing_paths(file_index))
        end do
        input_files(file_count+1) = energy_levels_startup%inputs(2)
        call write_run_startup (output_unit, "energy-levels", startup=energy_levels_startup, input_files=input_files)
    end if
    merged_level_count = 0
    summary_count = 0
    allocate(summaries(max(1, file_count)))
    include_configuration_column = .false.
    allocate(merged_levels(0))
    select case (file_count)
    case (0)
        write (output_unit, '(A)') usage, &
            'Enter one state name or mixing file per line (blank line or EOF to finish).'
        do
            call read_state_entry(mixing_path_input, input_read_status)
            if (input_read_status == iostat_end .and. len(mixing_path_input) == 0) exit
            if (input_read_status /= 0 .and. input_read_status /= iostat_end) call fail('standard input', &
                'cannot read state name or mixing file')
            mixing_path_input = trim(adjustl(mixing_path_input))
            if (len(mixing_path_input) == 0) exit
            call read_mixing_file(resolve_mixing_file(mixing_path_input, interactive=.true.), merged_levels, &
                merged_level_count, include_configuration_column)
            if (input_read_status == iostat_end) exit
        end do
    case default
        do file_index = 1, file_count
            call read_mixing_file(resolve_mixing_file(trim(mixing_paths(file_index)), interactive=.false.), merged_levels, &
                merged_level_count, include_configuration_column)
        end do
    end select
    if (merged_level_count == 0) call fail('input', 'no energy levels found')
    call report%stage(stage_input)
    do file_index = 1, summary_count
        associate (item => summaries(file_index))
            call report%field("Mixing file", item%path)
            write (output_unit, '(4x,a,i0)') &
                'symmetry_block_count = ', item%blocks, 'csf_count            = ', item%csfs, &
                'orbital_count        = ', item%orbitals, 'electron_count       = ', item%electrons
            if (allocated(item%labels)) call report%field("Level labels", item%labels)
        end associate
    end do
    ! A file or link created while reading must not be replaced.
    if (allocated(output_path) .and. table_unit == output_unit) call open_table('new')
    if (table_unit == output_unit) call report%stage(stage_results)
    call print_levels(table_unit, merged_levels(:merged_level_count), include_configuration_column)
    if (allocated(output_path)) then
        close (table_unit, iostat=output_status, iomsg=output_message)
        if (output_status /= 0) call fail(output_path, trim(output_message), stage_output)
        call report%output("Energy levels", output_path)
    end if
    write (output_unit, '(a)') ''
    call write_timestamp (output_unit, 'Date and Time:')

contains

    subroutine open_table(file_status)
        character(*), intent(in) :: file_status

        open (newunit=table_unit, file=output_path, status=file_status, action='write', position='rewind', &
            iostat=output_status, iomsg=output_message)
        if (output_status /= 0) call fail(output_path, trim(output_message), stage_output)
    end subroutine open_table

    subroutine check_input_path(path)
        use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char
        character(*), intent(in) :: path
        integer :: connected_unit, status

        interface
            integer(c_int) function same_file(input, output) bind(C, name="energy_levels_same_file")
                import :: c_int, c_char
                implicit none (type, external)
                character(kind=c_char), intent(in) :: input(*), output(*)
            end function same_file
        end interface

        if (table_unit == output_unit) return
        ! Check the connected unit and aliases that the runtime may not recognize.
        inquire (file=path, number=connected_unit, iostat=status)
        if (status /= 0) call fail(path, 'cannot check input file identity')
        status = same_file(path//c_null_char, output_path//c_null_char)
        if (status < 0) call fail(path, 'cannot check input file identity')
        if (connected_unit == table_unit .or. status == 1) &
            call fail(output_path, 'output would overwrite input file: '//path, stage_output)
    end subroutine check_input_path

    subroutine read_command_line(paths, path_count, export_path)
        character(len=:), allocatable, intent(out) :: paths(:), export_path
        integer, intent(out) :: path_count
        character(len=:), allocatable :: argument
        integer :: item, argument_size, longest, argument_status
        logical :: expecting_output_path

        longest = 0
        do item = 1, command_argument_count()
            call get_command_argument(item, length=argument_size)
            longest = max(longest, argument_size)
        end do
        allocate(character(longest) :: paths(command_argument_count()), argument)
        expecting_output_path = .false.
        path_count = 0
        do item = 1, command_argument_count()
            call get_command_argument(item, value=argument, status=argument_status)
            if (argument_status /= 0 .or. len_trim(argument) == 0) call fail('command line', 'empty or unreadable argument')
            if (expecting_output_path) then
                export_path = trim(argument)
                expecting_output_path = .false.
            else if (argument == '--output') then
                if (allocated(export_path)) call fail('command line', '--output can only be used once')
                expecting_output_path = .true.
            else if (command_argument_count() == 1 .and. (argument == '--help' .or. argument == '-h')) then
                write (output_unit, '(A)') usage
                stop, quiet=.true.
            else
                path_count = path_count + 1
                paths(path_count) = argument
            end if
        end do
        if (expecting_output_path) call fail('command line', '--output requires a file path')
    end subroutine read_command_line

    subroutine read_mixing_file(mixing_file_path, level_table, populated_level_count, include_configuration_column)
        ! Arguments
        character(len=*), intent(in) :: mixing_file_path
        type(level), allocatable, intent(inout) :: level_table(:)
        integer, intent(inout) :: populated_level_count
        logical, intent(inout) :: include_configuration_column

        ! Local declarations
        type(level), allocatable :: expanded_level_table(:)
        type(input_summary), allocatable :: expanded_summaries(:)
        type(symmetry_block), allocatable :: file_symmetry_blocks(:)
        character(len=12) :: block_total_j_text
        character :: block_parity_symbol
        integer :: allocation_status, file_level_count, symmetry_block_count
        integer :: symmetry_block_index, block_csf_count, block_level_count, two_j_plus_one, parity_code, first_block_level_index, &
            & last_block_level_index, expected_last_file_level_index, suffix_start
        type(mixing_file) :: input_file
        integer :: block_read_status
        character(:), allocatable :: input_message

        suffix_start = index(mixing_file_path, '.', back=.true.)
        call check_input_path(mixing_file_path)
        call open_mixing_input(input_file, mixing_file_path, status=block_read_status, message=input_message)
        if (block_read_status /= 0) call fail(mixing_file_path, input_message)
        file_level_count = input_file%level_count
        symmetry_block_count = input_file%block_count
        if (file_level_count < 0 .or. symmetry_block_count < 0 .or. file_level_count > huge(populated_level_count) - &
            populated_level_count) &
            call fail(mixing_file_path, 'invalid mixing header counts')

        expected_last_file_level_index = populated_level_count + file_level_count
        if (expected_last_file_level_index > size(level_table)) then
            allocate(expanded_level_table(max(expected_last_file_level_index, size(level_table) + min(size(level_table), &
                huge(populated_level_count) - size(level_table)))), stat=allocation_status)
            if (allocation_status /= 0) call fail(mixing_file_path, 'cannot allocate energy levels')
            expanded_level_table(:populated_level_count) = level_table(:populated_level_count)
            call move_alloc(expanded_level_table, level_table)
        end if
        allocate(file_symmetry_blocks(symmetry_block_count), stat=allocation_status)
        if (allocation_status /= 0) call fail(mixing_file_path, 'cannot allocate symmetry blocks')
        last_block_level_index = populated_level_count
        do
            call next_mixing_block(input_file, symmetry_block_index, block_csf_count, block_level_count, &
                two_j_plus_one, parity_code, block_read_status)
            if (block_read_status == iostat_end) exit
            if (block_read_status /= 0) call fail(mixing_file_path, 'cannot read symmetry block header')
            if (block_level_count > expected_last_file_level_index - last_block_level_index) call fail(mixing_file_path, &
                'invalid root count in symmetry block')
            block_total_j_text = format_j(two_j_plus_one - 1)
            block_parity_symbol = merge('+', '-', parity_code == 1)
            first_block_level_index = last_block_level_index + 1
            last_block_level_index = last_block_level_index + block_level_count
            file_symmetry_blocks(symmetry_block_index) = symmetry_block(first_block_level_index, block_level_count)
            block
                ! Read contiguous arrays before copying into the strided components of the level table.
                integer :: block_roots(block_level_count)
                real(real64) :: block_energies(block_level_count), hamiltonian_energy_shift

                call read_mixing_levels(input_file, block_roots, hamiltonian_energy_shift, block_energies)
                if (any(block_roots < 1)) call fail(mixing_file_path, 'invalid root position')
                level_table(first_block_level_index:last_block_level_index)%root_position_in_symmetry_block = block_roots
                level_table(first_block_level_index:last_block_level_index)%energy_hartree = &
                    block_energies + hamiltonian_energy_shift
            end block
            level_table(first_block_level_index:last_block_level_index)%total_j_text = block_total_j_text
            level_table(first_block_level_index:last_block_level_index)%parity_symbol = block_parity_symbol
        end do
        close (input_file%unit)
        if (last_block_level_index /= expected_last_file_level_index) call fail(mixing_file_path, &
            'mixing records disagree with header counts')

        if (summary_count == size(summaries)) then
            allocate(expanded_summaries(2*summary_count))
            expanded_summaries(:summary_count) = summaries
            call move_alloc(expanded_summaries, summaries)
        end if
        summary_count = summary_count + 1
        associate (item => summaries(summary_count))
            item%path = mixing_file_path
            item%blocks = symmetry_block_count
            item%csfs = input_file%csf_count
            item%orbitals = input_file%orbital_count
            item%electrons = input_file%electron_count
        end associate
        if (suffix_start > 0 .and. file_level_count > 0) then
            select case (mixing_file_path(suffix_start:))
            case ('.mix', '.cimix')
                call read_labels(lsj_label_path(mixing_file_path(:suffix_start-1), &
                    mixing_file_path(suffix_start:) == '.cimix'), level_table, file_symmetry_blocks, include_configuration_column)
            end select
        end if
        populated_level_count = expected_last_file_level_index
    end subroutine read_mixing_file

    function format_j(two_j) result(total_j_text)
        ! Arguments
        integer, intent(in) :: two_j
        character(len=12) :: total_j_text

        if (mod(two_j, 2) == 0) then
            write (total_j_text, '(I0)') two_j/2
        else
            write (total_j_text, '(I0,A)') two_j, '/2'
        end if
    end function format_j

    subroutine read_labels(label_file_path, level_table, file_symmetry_blocks, include_configuration_column)
        ! Arguments
        character(len=*), intent(in) :: label_file_path
        type(level), intent(inout) :: level_table(:)
        type(symmetry_block), intent(in) :: file_symmetry_blocks(:)
        logical, intent(inout) :: include_configuration_column

        ! Local declarations
        character(len=lsj_label_start_column+lsj_label_width-1) :: label_record
        character(len=4) :: label_total_j_text
        character :: label_parity_symbol
        real(real64) :: label_energy_hartree
        integer :: label_input_unit, label_io_status, label_root, block_index, first, count, position
        logical :: label_file_exists

        inquire (file=label_file_path, exist=label_file_exists, iostat=label_io_status)
        if (label_io_status /= 0) call fail(label_file_path, 'cannot check for LSJ labels')
        if (.not. label_file_exists) return
        call check_input_path(label_file_path)
        open (newunit=label_input_unit, file=label_file_path, form='formatted', status='old', action='read', iostat=label_io_status)
        if (label_io_status /= 0) call fail(label_file_path, 'cannot open LSJ labels')
        summaries(summary_count)%labels = label_file_path
        read (label_input_unit, '(A)', iostat=label_io_status) label_record
        if (label_io_status /= 0) call fail(label_file_path, 'cannot read LSJ label header')
        if (index(label_record, 'Energy Total') == 0) call fail(label_file_path, 'invalid LSJ label header')
        include_configuration_column = .true.
        do
            read (label_input_unit, '(A)', iostat=label_io_status) label_record
            if (label_io_status == iostat_end) exit
            if (label_io_status /= 0) call fail(label_file_path, 'cannot read LSJ label record')
            ! An I3 root number can overflow in the producer.
            if (label_record(:3) == '' .or. label_record(:3) == '***') cycle
            read (label_record, '(I3,1X,A4,5X,A1,8X,F16.9)', iostat=label_io_status) label_root, label_total_j_text, &
                label_parity_symbol, label_energy_hartree
            if (label_io_status /= 0) call fail(label_file_path, 'invalid LSJ level fields')
            if (label_root < 1 .or. .not. ieee_is_finite(label_energy_hartree)) call fail(label_file_path, &
                'invalid LSJ position or energy')
            read (label_input_unit, '(A)', iostat=label_io_status) label_record
            if (label_io_status /= 0) call fail(label_file_path, 'cannot read leading LSJ component')
            if (label_record(:7) /= '' .or. len_trim(label_record) < lsj_label_start_column) call fail(label_file_path, &
                'missing leading LSJ configuration')

            ! jj2lsj writes the physical root, even for sparse or reordered ASF selections.
            do block_index = 1, size(file_symmetry_blocks)
                first = file_symmetry_blocks(block_index)%first_level_index
                count = file_symmetry_blocks(block_index)%block_level_count
                if (count == 0) cycle
                if (level_table(first)%total_j_text /= adjustl(label_total_j_text) .or. &
                    level_table(first)%parity_symbol /= label_parity_symbol) cycle
                associate (levels => level_table(first:first+count-1))
                    position = findloc(levels%root_position_in_symmetry_block, label_root, dim=1)
                    if (position == 0) then
                        ! Legacy ordinals are unambiguous only when the two numbering ranges are disjoint.
                        if (label_root > count) cycle
                        if (any(levels%root_position_in_symmetry_block <= count)) cycle
                        position = label_root
                    end if
                    if (abs(levels(position)%energy_hartree - label_energy_hartree) >= label_energy_tolerance_hartree) cycle
                    levels(position)%leading_lsj_label = label_record(lsj_label_start_column:)
                end associate
                exit
            end do
        end do
        close (label_input_unit)
    end subroutine read_labels

    recursive subroutine sort_by_energy(level_table, level_order, merge_workspace)
        ! Arguments
        type(level), intent(in) :: level_table(:)
        integer, intent(inout) :: level_order(:), merge_workspace(:)

        ! Local declarations
        integer :: left_half_count, left_cursor, right_cursor, merged_index

        left_half_count = size(level_order)/2
        if (left_half_count == 0) return
        call sort_by_energy(level_table, level_order(:left_half_count), merge_workspace(:left_half_count))
        call sort_by_energy(level_table, level_order(left_half_count+1:), merge_workspace(left_half_count+1:))
        left_cursor = 1
        right_cursor = left_half_count + 1
        do merged_index = 1, size(level_order)
            if (left_cursor > left_half_count .or. right_cursor > size(level_order)) exit
            if (level_table(level_order(left_cursor))%energy_hartree <= level_table(level_order(right_cursor))%energy_hartree) then
                merge_workspace(merged_index) = level_order(left_cursor)
                left_cursor = left_cursor + 1
            else
                merge_workspace(merged_index) = level_order(right_cursor)
                right_cursor = right_cursor + 1
            end if
        end do
        if (left_cursor <= left_half_count) then
            merge_workspace(merged_index:) = level_order(left_cursor:left_half_count)
        else
            merge_workspace(merged_index:) = level_order(right_cursor:)
        end if
        level_order = merge_workspace
    end subroutine sort_by_energy

    subroutine print_levels(table_unit, level_table, include_configuration_column)
        ! Arguments
        integer, intent(in) :: table_unit
        type(level), intent(in) :: level_table(:)
        logical, intent(in) :: include_configuration_column

        ! Local declarations
        character(len=:), allocatable :: table_rule, table_heading
        character(len=4) :: fixed_width_j_text
        character(1200) :: row
        integer, allocatable :: level_order(:), merge_workspace(:)
        integer :: table_row_index, max_fixed_j_width
        real(real64) :: ground_energy_hartree, previous_level_energy_hartree, excitation_wavenumber_cm, neighbor_interval_cm

        allocate(level_order(size(level_table)), merge_workspace(size(level_table)))
        level_order = [(table_row_index, table_row_index=1,size(level_table))]
        call sort_by_energy(level_table, level_order, merge_workspace)

        write (table_unit, '(A)') '', ' Energy levels for ...'
        write (table_unit, '(A,F14.5)') ' Rydberg constant is ', rydberg_wavenumber_cm
        table_heading = ' No Pos  J Parity Energy Total  Levels   Splitting'
        if (include_configuration_column) then
            table_heading = table_heading//'     Configuration'
            table_rule = repeat('-', terminal_columns)
            write (table_unit, '(A)') ' Splitting is the energy difference with the lower neighbor'
        else
            table_rule = repeat('-', 73)
            write (table_unit, '(A)') ' No - Serial number of the state; Pos - Position of the state within the ', &
                ' J/P block; Splitting is the energy difference with the lower neighbor'
        end if
        write (table_unit, '(A)') table_rule, table_heading, '                    (a.u.)     (cm^-1)    (cm^-1)', table_rule
        ground_energy_hartree = level_table(level_order(1))%energy_hartree
        previous_level_energy_hartree = ground_energy_hartree
        do table_row_index = 1, size(level_order)
            associate (current_level => level_table(level_order(table_row_index)))
                excitation_wavenumber_cm = (current_level%energy_hartree - ground_energy_hartree)*hartree_to_wavenumber_cm
                neighbor_interval_cm = (current_level%energy_hartree - previous_level_energy_hartree)*hartree_to_wavenumber_cm
                max_fixed_j_width = merge(4, 3, index(current_level%total_j_text, '/') > 0)
                ! Keep one separating blank even when F11.2 rounds the excitation up to eight integer digits.
                if (table_row_index <= 999 .and. current_level%root_position_in_symmetry_block <= 99 .and. &
                    & len_trim(current_level%total_j_text) <= max_fixed_j_width .and. abs(current_level%energy_hartree) <= &
                        99999.0_real64 .and. &
                    & excitation_wavenumber_cm < 1.0e7_real64 - 0.005_real64) then
                    fixed_width_j_text = adjustr(current_level%total_j_text(:4))
                    if (scan(fixed_width_j_text, '/') == 0) fixed_width_j_text = fixed_width_j_text(2:)//' '
                    write (row, '(2I3,1X,A4,1X,A1,1X,F14.7,2F11.2,1X,A)') &
                        table_row_index, current_level%root_position_in_symmetry_block, fixed_width_j_text, &
                            current_level%parity_symbol, current_level%energy_hartree, excitation_wavenumber_cm, &
                                neighbor_interval_cm, &
                            & trim(current_level%leading_lsj_label)
                else
                    write (row, '(I0,1X,I0,1X,A,1X,A1,1X,F0.7,1X,F0.2,1X,F0.2,1X,A)') &
                        table_row_index, current_level%root_position_in_symmetry_block, trim(current_level%total_j_text), &
                            current_level%parity_symbol, current_level%energy_hartree, &
                        excitation_wavenumber_cm, neighbor_interval_cm, trim(current_level%leading_lsj_label)
                end if
                ! File readers require one record per level. Mark terminal continuations explicitly.
                if (table_unit == output_unit) then
                    call report%result(row)
                else
                    write (table_unit, "(a)", iostat=output_status, iomsg=output_message) trim(row)
                    if (output_status /= 0) call fail(output_path, trim(output_message), stage_output)
                end if
                previous_level_energy_hartree = current_level%energy_hartree
            end associate
        end do
        write (table_unit, '(A)') table_rule
    end subroutine print_levels

    subroutine fail(input_context, message, stage)
        ! Arguments
        character(len=*), intent(in) :: input_context, message
        character(*), optional, intent(in) :: stage

        if (present(stage)) then
            call report%error(stage, 'energy-levels: '//input_context//': '//message)
        else
            call report%error(stage_input, 'energy-levels: '//input_context//': '//message)
        end if
        error stop 1, quiet=.true.
    end subroutine fail
end program energy_levels_main
