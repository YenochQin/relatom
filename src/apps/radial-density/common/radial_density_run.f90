! Read the calculation state and compute radial densities and natural orbitals in serial or MPI mode.
module radial_density_run
    use application_config, only: cfg_flag, cfg_text, cfg_source, cfg_int
    use calculation_state_files, only: natural_orbital_path
    use run_report, only: terminal_report, stage_density, stage_input, stage_output
    use property_report, only: report_property_inputs
    use mixing_file_format, only: mixing_file
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_state_files, only: state_name_length, orbital_input_path, mixing_input_path
    use calculation_input_defaults, only: nondefault_options_flag
    use density_parallel, only: density_fail, parallel_finish, parallel_start, &
        mpi_rank
    use density_calculation, only: calculate_density

    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use density_parallel, only: load_density_basis, read_nucleus_data

    use read_radial_density_input_interface, only: read_radial_density_input
    use read_mixing_blocks_interface, only: read_mixing_blocks

    use log_factorial_table, only: initialize_log_factorial_table
    implicit none (type, external)
    private
    public :: start, evaluate
    public :: parallel_finish
    public :: mpi_rank

    type, public :: calculation
        character(state_name_length+1) :: state_name
        type(terminal_report) :: report
        character(:), allocatable :: density_report_path, natural_path
        integer :: mixing_file_kind, orbital_ordering
    end type
contains
    subroutine start(job)
        type(calculation), intent(out) :: job
        call parallel_start
        nondefault_options_flag = merge(0,1,cfg_flag("default_settings",.true.))
        job%state_name = cfg_text("conf")
        job%mixing_file_kind = merge(0,1,cfg_source())
        job%orbital_ordering = cfg_int("order",2)
    end subroutine start

    subroutine evaluate(job)
        type(calculation), intent(inout) :: job
        type(mixing_file) :: mixing
        logical :: density_output_exists
        call require_file(orbital_input_path(job%state_name))
        call require_file(mixing_input_path(job%state_name, job%mixing_file_kind == 0))
        if (job%mixing_file_kind == 0) then
            job%density_report_path = trim(job%state_name)//".cidensity"
        else
            job%density_report_path = trim(job%state_name)//".density"
        end if
        if (mpi_rank == 0) then
            inquire(file=trim(job%density_report_path), exist=density_output_exists)
            if (density_output_exists) &
                call density_fail("Density output already exists: "//trim(job%density_report_path), stage_output)
        end if
        call initialize_machine_constants
        call initialize_physical_constants
        ! Load the common basis and initialize each rank's radial and angular state.
        call load_density_basis(job%state_name)
        call read_nucleus_data(nucleus_data_filename)
        call read_radial_density_input(job%state_name)
        call read_mixing_blocks(job%state_name, job%mixing_file_kind, mixing)
        call initialize_log_factorial_table
        job%natural_path = natural_orbital_path(job%state_name, job%mixing_file_kind == 0)
        if (mpi_rank == 0) then
            call report_property_inputs(job%report, mixing, stage_density, &
                ordering=job%orbital_ordering)
        end if
        call calculate_density(job%density_report_path, job%natural_path, job%orbital_ordering)
        if (mpi_rank == 0) then
            call job%report%output("Density", job%density_report_path)
            call job%report%output("Natural orbitals", job%natural_path)
        end if
    end subroutine evaluate

    subroutine require_file(input_path)
        ! Arguments
        character(*), intent(in) :: input_path

        ! Local declarations
        logical :: input_exists
        inquire(file=input_path, exist=input_exists)
        if (.not.input_exists) call density_fail("Missing input file: "//input_path, stage_input)
    end subroutine require_file
end module radial_density_run
