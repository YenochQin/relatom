! Calculate electronic Landé factors using MPI-distributed matrix elements.
module gj_mpi_run
    use mpi_calculation_state, only: load_property_state
    use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit
    use mixing_file_format, only: mixing_file
    use property_report, only: report_property_inputs
    use run_report, only: terminal_report, stage_gj
    use nucleus_data_format, only: nucleus_data_filename
    use mpi_state, only: mpi_process_count, mpi_rank, processor_name, processor_name_length
    use selected_level_indices,          only: active_level_count
    use compute_gj_only_mpi_interface, only: compute_gj_only_mpi
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use calculation_state_files, only: state_name_length
    use radial_operations, only: initialize_physical_constants
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use machine_constants, only: initialize_machine_constants
    use write_lande_g_factors_interface, only: write_lande_g_factors
    use log_factorial_table, only: initialize_log_factorial_table
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: g_factor_banner, g_factor_startup
    use mpi_utilities, only: start_mpi_application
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
            "GJ_MPI", "This is the MPI Lande-factor program", &
            "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
            "name.gj or name.cigj", .true., banner=g_factor_banner, startup=g_factor_startup)
        call load_property_state("gj",job%state_name,job%mixing_file_kind)
    end subroutine start

    subroutine evaluate(job)
        type(calculation), intent(inout) :: job
        type(mixing_file) :: mixing
        integer :: storage_status
        real(real64), pointer :: diagonal_magnetic_elements(:), diagonal_anomalous_elements(:)
        call initialize_machine_constants
        call initialize_physical_constants
        call load_csf_basis_mpi(job%state_name)
        call read_mpi_nucleus_data(nucleus_data_filename)
        call read_hyperfine_options(job%state_name)
        call read_mixing_blocks(job%state_name, job%mixing_file_kind, mixing)
        call initialize_log_factorial_table
        allocate(diagonal_magnetic_elements(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "GJ_MPI: cannot allocate diagonal_magnetic_elements"
        allocate(diagonal_anomalous_elements(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "GJ_MPI: cannot allocate diagonal_anomalous_elements"
        if (mpi_rank == 0) call report_property_inputs(job%report, mixing, stage_gj)
        call compute_gj_only_mpi(diagonal_magnetic_elements, diagonal_anomalous_elements)
        if (mpi_rank == 0) call write_lande_g_factors(job%state_name, job%mixing_file_kind, diagonal_magnetic_elements, &
            diagonal_anomalous_elements, job%report)
        if (associated(diagonal_magnetic_elements)) then
            deallocate(diagonal_magnetic_elements)
        else
            write(error_unit,'(a)') "GJ_MPI: diagonal_magnetic_elements is not allocated"
        end if
        if (associated(diagonal_anomalous_elements)) then
            deallocate(diagonal_anomalous_elements)
        else
            write(error_unit,'(a)') "GJ_MPI: diagonal_anomalous_elements is not allocated"
        end if
        call release_shared_csf()
    end subroutine evaluate

    subroutine finish(job)
        type(calculation), intent(inout) :: job
        call finish_mpi_application(mpi_rank, job%start_clock_count)
    end subroutine finish
end module gj_mpi_run
