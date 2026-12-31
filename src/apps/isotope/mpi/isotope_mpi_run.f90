! Calculate the electronic isotope-shift factors across MPI ranks.
module isotope_mpi_run
    use application_config, only: cfg_flag
    use mpi_calculation_state, only: load_property_state
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_file
    use run_report, only: terminal_report, stage_isotope
    use calculation_file_units, only: summary_output_unit
    use open_isotope_shift_angular_cache_interface, only: published_cache_path
    use nucleus_data_format, only: nucleus_data_filename
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_state_files, only: state_name_length
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use open_summary_file_interface, only: open_summary_file
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use csf_basis_blocks, only: cumulative_csf_counts
    use prepare_isotope_calculation_interface, only: prepare_isotope_calculation
    use log_factorial_table, only: initialize_log_factorial_table
    use calculate_isotope_shifts_mpi_interface, only: calculate_isotope_shifts_mpi
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: isotope_shift_banner, isotope_startup
    use mpi_utilities, only: start_mpi_application
    use mpi_io_errors, only: abort_input_mpi
    implicit none (type, external)
    private
    public :: start, evaluate, finish
    public :: mpi_rank

    type, public :: calculation
        type(terminal_report) :: report
        integer :: mixing_file_kind
        integer(int64) :: start_clock_count
        character(state_name_length+1) :: state_name
    end type
contains
    subroutine start(job)
        type(calculation), intent(out) :: job
        call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, job%start_clock_count, &
            "ISOTOPE_MPI", "This is the MPI RIS program", &
            "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
            "name.mcdhf.isotope-shift or name.ci.isotope-shift", .true., banner=isotope_shift_banner, &
                startup=isotope_startup)

        call load_property_state("isotope",job%state_name,job%mixing_file_kind)
    end subroutine start

    subroutine evaluate(job)
        type(calculation), intent(inout) :: job
        type(mixing_file) :: mixing
        logical :: higher_order
        integer :: mixing_level_ends(size(cumulative_csf_counts))
        call initialize_machine_constants
        call initialize_physical_constants
        call load_csf_basis_mpi(job%state_name)
        call read_mpi_nucleus_data(nucleus_data_filename)
        call prepare_isotope_calculation(job%state_name)
        call read_mixing_blocks(job%state_name, job%mixing_file_kind, mixing, abort_input_mpi, mixing_level_ends)
        if (mpi_rank == 0) call open_summary_file(job%state_name,job%mixing_file_kind)
        call initialize_log_factorial_table
        higher_order = cfg_flag("higher_order_field_shift")
        if (mpi_rank == 0) call report_property_inputs(job%report, mixing, stage_isotope, &
            higher_order=higher_order)
        call calculate_isotope_shifts_mpi(job%state_name, higher_order, mixing_level_ends)

        call release_shared_csf()
        if (mpi_rank == 0) then
            call finish_property_file(job%report, "Isotope shifts", summary_output_unit)
            call job%report%output("One-body cache", published_cache_path(1))
            call job%report%output("Two-body cache", published_cache_path(2))
        end if
    end subroutine evaluate

    subroutine finish(job)
        type(calculation), intent(inout) :: job
        call finish_mpi_application(mpi_rank, job%start_clock_count)
    end subroutine finish
end module isotope_mpi_run
