! Calculate hyperfine and magnetic matrix elements across MPI ranks.
module hyperfine_mpi_run
    use mpi_calculation_state, only: load_property_state
    use, intrinsic :: iso_fortran_env, only: int64
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs, finish_property_file
    use run_report, only: terminal_report, stage_hyperfine
    use open_summary_file_interface, only: hyperfine_output_unit
    use calculation_file_units, only: summary_output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_state_files, only: state_name_length
    use machine_constants, only: initialize_machine_constants
    use radial_operations, only: initialize_physical_constants
    use open_summary_file_interface, only: open_summary_file
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use write_input_summary_interface, only: write_input_summary
    use log_factorial_table, only: initialize_log_factorial_table
    use hyperfine_matrix_mpi, only: calculate_hyperfine_matrix_elements_mpi
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: hyperfine_banner, hyperfine_startup
    use mpi_utilities, only: start_mpi_application
    implicit none (type, external)
    private
    public :: start, prepare, load_basis, read_options, load_mixing, summarize, evaluate, publish, finish
    public :: mpi_rank

    type, public :: calculation
        type(terminal_report) :: report
        type(mixing_file) :: mixing
        integer :: mixing_file_kind
        integer(int64) :: start_clock_count
        character(state_name_length+1) :: state_name
    end type
contains
    subroutine start(job)
        type(calculation), intent(out) :: job
        call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, job%start_clock_count, &
            "HYPERFINE_MPI", "This is the MPI hyperfine structure program", &
            "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
            "name.(ci)hyperfine, name.(ci)hyperfine.off-diagonal", .true., banner=hyperfine_banner, &
                startup=hyperfine_startup)
        call load_property_state("hyperfine",job%state_name,job%mixing_file_kind)
    end subroutine start

    subroutine prepare(job)
        type(calculation), intent(inout) :: job
        call initialize_machine_constants
        call initialize_physical_constants
        if (mpi_rank == 0) call open_summary_file(job%state_name, job%mixing_file_kind)
    end subroutine prepare

    subroutine load_basis(job)
        type(calculation), intent(inout) :: job
        call load_csf_basis_mpi(job%state_name)
    end subroutine load_basis

    subroutine read_options(job)
        type(calculation), intent(inout) :: job
        call read_mpi_nucleus_data(nucleus_data_filename)
        call read_hyperfine_options(job%state_name)
    end subroutine read_options

    subroutine load_mixing(job)
        type(calculation), intent(inout) :: job
        call read_mixing_blocks(job%state_name, job%mixing_file_kind, job%mixing)
    end subroutine load_mixing

    subroutine summarize()
        if (mpi_rank == 0) call write_input_summary
        call initialize_log_factorial_table
    end subroutine summarize

    subroutine evaluate(job)
        type(calculation), intent(inout) :: job
        if (mpi_rank == 0) call report_property_inputs(job%report, job%mixing, stage_hyperfine)
        call calculate_hyperfine_matrix_elements_mpi
    end subroutine evaluate

    subroutine publish(job)
        type(calculation), intent(inout) :: job
        call release_shared_csf()
        if (mpi_rank == 0) then
            call finish_property_file(job%report, "Hyperfine", hyperfine_output_unit)
            call finish_property_file(job%report, "Off-diagonal", summary_output_unit)
        end if
    end subroutine publish

    subroutine finish(job)
        type(calculation), intent(inout) :: job
        call finish_mpi_application(mpi_rank, job%start_clock_count)
    end subroutine finish
end module hyperfine_mpi_run
