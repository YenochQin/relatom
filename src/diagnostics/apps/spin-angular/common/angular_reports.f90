! Only the standalone tools own report filenames and per-rank paths.
module angular_reports
    use config_options, only: rank_csv_path
    use angular_arguments, only: angular_input_options, reject_output_filename
    use application_config, only: cfg_text, cfg_flag
    use calculation_state_files, only: mpi_rank_label
    use angular_cache_statistics, only: open_cache_report
    use angular_record_trace, only: open_angular_record_trace
    use rangular_profile, only: open_stage_profile
    implicit none (type, external)
    private
    public :: read_report_options, open_serial_reports, open_rank_reports, csv_template

    type, public :: report_options
        character(:), allocatable :: timings, records, statistics
        logical :: detail = .false.
    end type
contains
    subroutine read_report_options(reports,cache_mib)
        type(report_options), intent(out) :: reports
        integer, optional, intent(in) :: cache_mib
        reports%timings = cfg_text("--timings")
        reports%records = cfg_text("--presort-records")
        reports%statistics = cfg_text("--reuse-stats")
        reports%detail = cfg_flag("--timing-detail")
        if (present(cache_mib)) then
            if (len(reports%statistics)>0 .and. cache_mib==0) error stop "--reuse-stats requires reuse_cache_mib > 0"
        end if
        call reject_output_filename(reports%timings)
        call reject_output_filename(reports%records)
        call reject_output_filename(reports%statistics)
    end subroutine

    subroutine check_inputs(options,reports)
        type(angular_input_options), intent(in) :: options
        type(report_options), intent(in) :: reports
        if (conflict(reports%timings)) error stop "Timings must use a separate filename"
        if (conflict(reports%statistics)) error stop "Reuse statistics must use a separate filename"
        if (conflict(reports%records)) error stop "Presort records must use a separate filename"
    contains
        logical function conflict(path)
            character(*), intent(in) :: path
            conflict = len(path)>0 .and. (path==options%input_filename .or. path==options%header_filename)
        end function
    end subroutine

    subroutine open_serial_reports(options,reports,cache_mib)
        type(angular_input_options), intent(in) :: options
        type(report_options), intent(in) :: reports
        integer, intent(in) :: cache_mib
        call check_inputs(options,reports)
        call open_stage_profile(reports%timings,reports%detail)
        call open_angular_record_trace(reports%records)
        call open_cache_report(reports%statistics,cache_mib>0)
    end subroutine

    function csv_template(filename) result(path)
        character(*), intent(in) :: filename
        character(:), allocatable :: path

        path = rank_csv_path(filename, "<rank>")
        if (path /= "" .and. index(path, "/") /= 1) path = "<scratch>/<rank>/"//path
    end function

    subroutine open_rank_reports(options,reports,rank)
        type(angular_input_options), intent(in) :: options
        type(report_options), intent(in) :: reports
        integer, intent(in) :: rank
        call check_inputs(options,reports)
        if (len(reports%timings)>0) call open_stage_profile(rank_csv_path(reports%timings,mpi_rank_label(rank)),reports%detail)
        if (len(reports%records)>0) call open_angular_record_trace(rank_csv_path(reports%records,mpi_rank_label(rank)))
    end subroutine
end module angular_reports
