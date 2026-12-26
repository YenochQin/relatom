! Shared serial and rank-zero terminal summaries for configuration interaction.
module ci_report
    use iso_fortran_env, only: int64
    use run_report, only: terminal_report, stage_input, stage_ci
    use terminal_output, only: write_field
    implicit none (type, external)
    private
    public :: report_ci_input, report_ci_integrals, report_ci_solution, report_ci_output
contains
    subroutine report_ci_input(report, state, descriptor, orbitals, restart, is_restart, labels)
        use block_level_selection, only: report_selected_blocks
        use csf_descriptor_reader, only: descriptor_header_path
        use hamiltonian_correction_flags, only: include_transverse_interaction, estimate_self_energy
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: state, descriptor, orbitals, restart, labels(:)
        logical, intent(in) :: is_restart

        call report%stage(stage_input)
        call report%field("State", state)
        call report%field("CSF file", descriptor)
        call report%field("CSF header", descriptor_header_path(descriptor))
        if (is_restart) then
            call report%field("Restart state", restart)
        else
            call report%field("Orbitals", orbitals)
        end if
        call report%field("Breit", merge("Yes", "No ", include_transverse_interaction))
        call report%field("QED self-energy", merge("In Hamiltonian", "After solution", estimate_self_energy))
        call report_selected_blocks(report, labels, selected=.true.)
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

    subroutine report_ci_output(report, prefix, log_path, restart, written, source, settings)
        use calculation_state_files, only: ci_mixing_suffix
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: prefix, log_path, restart
        logical, intent(in) :: written, source, settings

        call report%output("Mixing", trim(prefix)//ci_mixing_suffix)
        call report%output("Summary", trim(prefix)//".cisum")
        call report%output("Log", log_path)
        call report%output("Restart", restart, written)
        call report%output("Matrix receipt", restart//".source", source)
        call report%output("Matrix settings", restart//".settings", settings)
    end subroutine
end module ci_report
