! Rank-zero summaries of the confirmed grid, state and already validated mixing directory.
module property_report
    use radial_config, only: record_radial_config
    use application_config, only: record_config
    use iso_fortran_env, only: output_unit
    use run_report, only: terminal_report, stage_configurations
    use terminal_output, only: report_mixing_counts, report_mixing_heading, report_mixing_block
    use mixing_file_format, only: mixing_file
    implicit none (type, external)
    private
    public :: report_property_inputs, finish_property_file
contains
    subroutine report_property_inputs(report, mixing, stage, higher_order, ordering)
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: stage
        type(mixing_file), intent(in) :: mixing
        logical, optional, intent(in) :: higher_order
        integer, optional, intent(in) :: ordering
        integer :: block

        call record_radial_config()
        if (present(ordering)) call record_config("order",ordering)
        if (present(higher_order)) call record_config("higher_order_field_shift",higher_order)
        call report%stage(stage_configurations)
        call report%stage(stage)
        call report_mixing_counts(mixing%electron_count, mixing%csf_count, mixing%orbital_count, &
            mixing%block_count, "orbital_count")
        call report_mixing_heading(stored=.true.)
        do block = 1, mixing%block_count
            associate (entry => mixing%block_directory(:,block))
                call report_mixing_block(block, int(entry(3)), int(entry(4)), int(entry(1))+1, int(entry(2)), stored=.true.)
            end associate
        end do
        if (any(mixing%block_directory(4,:) == 0)) write(output_unit, "(a)") &
            "The average energy includes only symmetry blocks with computed eigenstates."
    end subroutine

    ! Take the name from this run's open unit, including user-selected paths.
    subroutine finish_property_file(report, role, unit)
        use grasp_parameters, only: max_path_length
        use input_error_handling, only: close_output, fail_file_io
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: role
        integer, intent(in) :: unit
        character(max_path_length) :: path
        character(512) :: message
        integer :: status

        inquire(unit=unit, name=path, iostat=status, iomsg=message)
        if (status /= 0) call fail_file_io("Identify "//role, status, message)
        call close_output(unit, trim(path))
        call report%output(role, trim(path))
    end subroutine

end module property_report
