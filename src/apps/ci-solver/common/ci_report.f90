! Shared serial and rank-zero terminal summaries for configuration interaction.
module ci_report
    use application_config, only: record_config, cfg_flag
    use iso_fortran_env, only: int64
    use run_report, only: terminal_report, stage_configurations, stage_ci
    use terminal_output, only: write_field
    implicit none (type, external)
    private
    public :: report_ci_input, report_ci_integrals, report_ci_solution, report_ci_output
contains
    subroutine report_ci_input(report,is_restart)
        use atomic_calculation_state, only: speed_of_light_au
        type(terminal_report), intent(inout) :: report
        logical, intent(in) :: is_restart

        if (.not.is_restart.and..not.cfg_flag("default_settings",.true.)) &
            call record_config("speed_of_light_au",speed_of_light_au)
        call report%stage(stage_configurations)
        call report%stage(stage_ci)
    end subroutine

    subroutine report_ci_integrals(one_body, two_body)
        integer, intent(in) :: one_body, two_body
        character(64) :: text

        write(text, "(a,i0,a,i0)") "One-body = ", one_body, ", Slater = ", two_body
        call write_field("Radial integrals", text)
    end subroutine

    subroutine report_ci_solution(stored, roots, distributed, from_restart)
        integer(int64), intent(in) :: stored
        integer, intent(in) :: roots
        logical, intent(in) :: distributed, from_restart
        character(64) :: text

        if (from_restart) call write_field("Radial integrals", "Counts unavailable on restart")
        write(text, "(i0,a)") stored, " stored lower-triangle elements"
        if (distributed) text = trim(text)//" (max per rank)"
        call write_field("Matrix", text)
        if (roots == 0) then
            call write_field("Block status", "Matrix only, no roots requested")
        else
            write(text, "(a,i0)") "Solved roots = ", roots
            call write_field("Block status", text)
        end if
    end subroutine

    subroutine report_ci_output(report, prefix, restart, written, source, settings)
        use calculation_state_files, only: ci_mixing_suffix
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: prefix, restart
        logical, intent(in) :: written, source, settings

        call report%output("Mixing", trim(prefix)//ci_mixing_suffix)
        call report%output("Summary", trim(prefix)//".cisum")
        call report%output("Restart", restart, written)
        call report%output("Matrix receipt", restart//".source", source)
        call report%output("Matrix settings", restart//".settings", settings)
    end subroutine
end module ci_report
