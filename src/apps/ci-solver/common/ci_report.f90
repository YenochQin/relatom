! Shared serial and rank-zero terminal summaries for configuration interaction.
module ci_report
    use application_config, only: record_config, cfg_flag
    use iso_fortran_env, only: int64
    use run_report, only: terminal_report, stage_configurations, stage_ci
    use terminal_output, only: write_field
    implicit none (type, external)
    private
    public :: report_ci_input, report_ci_counts, report_ci_solution, report_ci_output
contains
    subroutine report_ci_input(report,is_restart)
        use relativistic_parameters, only: relativity
        type(terminal_report), intent(inout) :: report
        logical, intent(in) :: is_restart

        if (.not.is_restart.and..not.cfg_flag("default_settings",.true.)) &
            call record_config("speed_of_light_au",relativity%speed_of_light_au)
        call report%stage(stage_configurations)
        call report%stage(stage_ci)
    end subroutine

    subroutine report_ci_counts(counts,cutoff)
        use ci_assembly_counts, only: n_counts,one_body,slater,t_terms,v_terms,breit_terms,core_terms, &
            vp,kinetic,vinti,first_breit
        use calculation_file_units, only: unit => summary_output_unit
        use hamiltonian_correction_flags, only: include_transverse_interaction, include_vacuum_polarization, &
            include_normal_mass_shift, include_specific_mass_shift
        use iso_fortran_env, only: real64
        integer(int64), intent(in) :: counts(n_counts)
        real(real64), intent(in) :: cutoff
        character(80) :: text

        if (any(counts<0)) error stop "Negative CI assembly statistics"
        write(text, "(a,i0,a,i0)") "One-body = ", counts(one_body), ", Slater = ", counts(slater)
        call write_field("Radial integrals", text)
        write(unit,'("block_matrix_element_cutoff = ",es18.10e3)') cutoff
        write(unit,'(a,i0)') "Dirac-Coulomb one-electron radial integrals: ",counts(one_body)
        write(unit,'(a,i0)') "One-electron angular coefficients above the cutoff: ",counts(t_terms)
        write(unit,'(a,i0)') "Coulomb two-electron radial integrals: ",counts(slater)
        write(unit,'(a,i0)') "Two-electron angular coefficients above the cutoff: ",counts(v_terms)
        if (include_transverse_interaction) then
            write(unit,'(a,/,6(1x,i0))') "Transverse two-electron radial integrals by type:",counts(first_breit:)
            write(unit,'(a,i0)') "Breit coefficients above the cutoff: ",counts(breit_terms)
            write(unit,'(a,i0)') "Closed-shell Breit coefficients above the cutoff: ",counts(core_terms)
        end if
        if (include_vacuum_polarization) write(unit,'(a,i0)') "Vacuum polarisation integrals: ",counts(vp)
        if (include_normal_mass_shift) write(unit,'(a,i0)') "Kinetic energy integrals: ",counts(kinetic)
        if (include_specific_mass_shift) write(unit,'(a,i0)') "Vinti integrals: ",counts(vinti)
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
