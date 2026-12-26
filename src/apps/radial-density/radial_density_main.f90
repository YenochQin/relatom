! Read the calculation state and compute radial densities and natural orbitals in serial or MPI mode.
program radial_density
    use input_error_handling, only: flush_answer_prompt
    ! Module dependencies
    use calculation_state_files, only: natural_orbital_path
    use run_report, only: terminal_report, stage_density, stage_input, stage_output
    use property_report, only: report_property_inputs, finish_property_debug
    use mixing_file_format, only: mixing_file
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_state_files, only: state_name_length, orbital_input_path, mixing_input_path, &
        read_state_name, property_state_arguments
    use calculation_input_defaults, only: nondefault_options_flag
    use debug_output_settings, only: matrix_element_screening_cutoff
    use density_parallel, only: broadcast_options, density_abort, density_fail, parallel_finish, parallel_start, &
        mpi_rank, mpi_process_count, radial_density_program_name
    use density_calculation, only: calculate_density
    use yes_no_input, only: read_yes_no

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants
    use density_parallel, only: load_density_basis, read_nucleus_data

    ! Procedure interfaces
    use read_radial_density_input_interface, only: read_radial_density_input
    use read_mixing_blocks_interface, only: read_mixing_blocks

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table
    use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
    implicit none (type, external)
    character(state_name_length+1) :: state_name
    character(256) :: ordering_read_message
    type(terminal_report) :: report
    type(mixing_file) :: mixing
    character(:), allocatable :: density_report_path, natural_path
    integer :: mixing_file_kind, orbital_ordering, input_status, ordering_read_status, core_subshell_count
    logical :: use_default_settings, density_output_exists, use_interactive_input
    logical :: use_ci_mixing

    call parallel_start
    state_name = ""
    mixing_file_kind = 1
    nondefault_options_flag = 0
    orbital_ordering = 2
    input_status = 0
    matrix_element_screening_cutoff = 1.0e-10_real64
    use_interactive_input = command_argument_count() == 0
    if (mpi_rank == 0) then
        if (use_interactive_input) then
            use_default_settings = read_yes_no("Default settings? (y/n)", abort_handler=density_abort)
            if (.not.use_default_settings) nondefault_options_flag = 1
            if (mpi_process_count > 1 .and. nondefault_options_flag /= 0) then
                write(error_unit,*) "MPI runs support default settings only, as in RHFS/RIS."
                input_status = 2
            else
                call read_state_name(state_name, status=input_status)
                if (input_status == 0) then
                    use_ci_mixing = read_yes_no("Mixing coefficients from a CI calc.? (y/n)", abort_handler=density_abort)
                    if (use_ci_mixing) mixing_file_kind = 0
                end if
            end if
        else
            call property_state_arguments(radial_density_program_name, state_name, mixing_file_kind, &
                input_status, orbital_ordering)
        end if
    end if
    call broadcast_options(state_name, mixing_file_kind, nondefault_options_flag, orbital_ordering, input_status)
    if (input_status == 1) then
        call parallel_finish
        stop
    end if
    if (input_status /= 0) call density_fail("Invalid command line or interactive input", stage_input)

    call require_file(orbital_input_path(state_name))
    call require_file(mixing_input_path(state_name, mixing_file_kind == 0))
    if (mixing_file_kind == 0) then
        density_report_path = trim(state_name)//".cidensity"
    else
        density_report_path = trim(state_name)//".density"
    end if
    if (mpi_rank == 0) then
        inquire(file=trim(density_report_path), exist=density_output_exists)
        if (density_output_exists) call density_fail("Density output already exists: "//trim(density_report_path), stage_output)
    end if
    call configure_debug_output
    call initialize_machine_constants
    call initialize_physical_constants
    ! Load the common basis and initialize each rank's radial and angular state.
    call load_density_basis(state_name, core_subshell_count)
    call read_nucleus_data(nucleus_data_filename)
    call read_radial_density_input(state_name)
    call read_mixing_blocks(state_name, mixing_file_kind, mixing)
    call initialize_log_factorial_table
    if (mpi_rank == 0 .and. use_interactive_input) then
        write(output_unit,*) "How do you want to order your eigenvectors?"
        write(output_unit,*) "1) Dominant component; 2) Decreasing occupation (preserving pure orbitals)"
        call flush_answer_prompt()
        read(*,*,iostat=ordering_read_status,iomsg=ordering_read_message) orbital_ordering
        write (output_unit, "(a)") ""
        if (ordering_read_status /= 0) then
            write(error_unit,*) "Cannot read orbital ordering: ", trim(ordering_read_message)
            input_status = 2
        else if (orbital_ordering /= 1 .and. orbital_ordering /= 2) then
            input_status = 2
        end if
    end if
    call broadcast_options(state_name, mixing_file_kind, nondefault_options_flag, orbital_ordering, input_status)
    if (input_status /= 0) call density_fail("Orbital ordering must be 1 or 2", stage_input)
    natural_path = natural_orbital_path(state_name, mixing_file_kind == 0)
    if (mpi_rank == 0) then
        call report_property_inputs(report, state_name, mixing_file_kind == 0, mixing, ordering=orbital_ordering)
        call report%stage(stage_density)
    end if
    call calculate_density(density_report_path, natural_path, orbital_ordering)
    if (mpi_rank == 0) then
        call report%output("Density", density_report_path)
        call report%output("Natural orbitals", natural_path)
        call finish_property_debug(report)
    end if
    call parallel_finish
contains
    subroutine require_file(input_path)
        ! Arguments
        character(*), intent(in) :: input_path

        ! Local declarations
        logical :: input_exists
        inquire(file=input_path, exist=input_exists)
        if (.not.input_exists) call density_fail("Missing input file: "//input_path, stage_input)
    end subroutine require_file
end program radial_density
