! Rank-zero summaries of the confirmed grid, state and already validated mixing directory.
module property_report
    use iso_fortran_env, only: output_unit
    use run_report, only: terminal_report, stage_input
    use terminal_output, only: report_mixing_counts, report_mixing_heading, report_mixing_block
    use calculation_state_files, only: state_files, files_for_state, mixing_input_path
    use mixing_file_format, only: mixing_file
    implicit none (type, external)
    private
    public :: report_grid, report_property_inputs, finish_property_file, finish_property_debug
contains
    subroutine report_grid(report)
        use atomic_calculation_state, only: speed_of_light_au
        use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        type(terminal_report), intent(in) :: report
        character(48) :: value

        write(value, "(es24.16e3)") speed_of_light_au
        call report%field("Light speed (au)", adjustl(value))
        write(value, "(i0,a)") radial_point_count, " points"
        call report%field("Radial grid", value)
        write(value, "(es24.16e3)") radial_grid_scale
        call report%field("RNT (Bohr)", adjustl(value))
        write(value, "(es24.16e3)") transformed_grid_step
        call report%field("H", adjustl(value))
        write(value, "(es24.16e3)") asymptotic_grid_step
        call report%field("HP (Bohr)", adjustl(value))
    end subroutine

    subroutine report_property_inputs(report, state, from_ci, mixing, higher_order, ordering)
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: state
        logical, intent(in) :: from_ci
        type(mixing_file), intent(in) :: mixing
        logical, optional, intent(in) :: higher_order
        integer, optional, intent(in) :: ordering
        type(state_files) :: files
        character(32) :: value
        integer :: block

        files = files_for_state(state)
        call report%stage(stage_input)
        call report%field("State", state)
        call report%field("CSF file", files%descriptors)
        call report%field("CSF header", files%header)
        call report%field("Mixing", mixing_input_path(state, from_ci))
        call report%field("Radial orbitals", files%orbitals)
        call report_grid(report)
        value = "Off"
        if (use_first_order_csf_perturbation) write(value, "(i0,a)") first_order_csf_cutoff, " variational CSFs"
        call report%field("First order", value)
        if (present(higher_order)) call report%field("Higher order", merge("Yes", "No ", higher_order))
        if (present(ordering)) then
            if (ordering == 1) then
                call report%field("Orbital ordering", "Dominant component")
            else
                call report%field("Orbital ordering", "Decreasing occupation (preserving pure orbitals)")
            end if
        end if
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

    ! Take the name from this run's open unit, including user-selected debug paths.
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

    subroutine finish_property_debug(report)
        use debug_output_settings, only: angular_debug_unit
        type(terminal_report), intent(inout) :: report

        if (angular_debug_unit /= -1) call finish_property_file(report, "Debug", angular_debug_unit)
    end subroutine
end module property_report
