! Shared terminal report. Call on rank zero only, using the terminal output unit.
module scf_report
    use radial_config, only: record_radial_config
    use application_config, only: record_config, cfg_flag, cfg_text, cfg_has
    use iso_fortran_env, only: real64, output_unit
    use run_report, only: terminal_report, stage_configurations, stage_spin_angular, stage_scf
    use terminal_output, only: write_field
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
    use atomic_calculation_state, only: selected_level_count, working_tolerance
    use scf_iteration_state, only: maximum_scf_iterations
    use fixed_orbital_flags, only: is_orbital_fixed
    implicit none (type, external)
    private
    public :: report_radial_issue, report_details
    public :: report_trial_failure, report_failure, orbital_label
    public :: report_input, report_output, report_mixing, report_result, report_stop, report_constraints, report_pair
contains
    function orbital_label(i) result(label)
        integer, intent(in) :: i
        character(5) :: label

        write(label,'(i0,a)') orbital_principal_n(i),trim(orbital_symmetry_labels(i))
    end function

    ! Snapshot the initial per-orbital policies before the first SCF update.
    subroutine record_scf_config()
        use scf_iteration_state, only: orbital_updates_per_scf_iteration, minimum_radial_solver_iterations, radial_solution_methods
        use radial_node_count_settings, only: relative_extremum_cutoff
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use orbital_inversion_flags, only: suppress_radial_inversion
        use scf_damping_factors, only: orbital_damping_factors
        integer :: i, method
        character(:), allocatable :: suppressed, damped
        character(6*orbital_count) :: methods(4)

        call record_config("working_tolerance",working_tolerance)
        call record_config("minimum_radial_solver_iterations",minimum_radial_solver_iterations)
        call record_config("orbital_updates_per_scf_iteration",orbital_updates_per_scf_iteration)
        call record_config("relative_extremum_cutoff",relative_extremum_cutoff)
        call record_config("enforce_orbital_orthogonality",enforce_orbital_orthogonality)

        methods = ""
        suppressed = ""
        damped = ""
        do i=1,orbital_count
            if (is_orbital_fixed(i)) cycle
            method = radial_solution_methods(i)
            methods(method) = trim(methods(method))//" "//trim(orbital_label(i))
            if (suppress_radial_inversion(i)) suppressed = suppressed//" "//trim(orbital_label(i))
            if (abs(orbital_damping_factors(i))>0.0_real64) damped = damped//" "//trim(orbital_label(i))
        end do
        call record_config("radial_methods",adjustl(methods))
        call record_config("suppress_radial_inversion",adjustl(suppressed))
        if (cfg_has("orbital_damping_factor")) call record_config("damping_orbitals",adjustl(damped))
    end subroutine

    subroutine report_input(report,angular,eol)
        use eol_weights, only: normalized_eol_weights
        use hamiltonian_symmetry_blocks, only: symmetry_block_count,csf_counts_by_block
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: angular
        logical, intent(in) :: eol
        real(real64), allocatable :: weights(:)
        character(80) :: value

        if (.not.cfg_flag("default_settings",.true.)) then
            call record_radial_config()
            if (eol) call record_scf_config()
        end if
        if (eol.and.selected_level_count>1.and.cfg_text("level_weighting")=="user") then
            allocate(weights(selected_level_count))
            call normalized_eol_weights(weights)
            call record_config("level_weights",weights)
        end if
        call report%stage(stage_configurations)
        call report%stage(stage_spin_angular)
        call report%field("Angular data",angular)
        write(value,'(i0)') symmetry_block_count
        call report%field("Symmetry blocks",value)
        write(value,'(i0)') sum(csf_counts_by_block(:symmetry_block_count))
        call report%field("CSF count",value)
        call report%stage(stage_scf)
    end subroutine

    subroutine report_output(report, orbitals, mixing, summary_path, eol)
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: orbitals, mixing, summary_path
        logical, intent(in) :: eol

        call report%output("Orbitals", orbitals)
        call report%output("Mixing", mixing, written=eol)
        call report%output("Summary", summary_path)
    end subroutine

    subroutine report_failure(message)
        character(*), intent(in) :: message
        type(terminal_report) :: report

        write(output_unit,'(/,a,/,a)') "  SCF result", "  Status            Failed"
        call report%error(stage_scf, message)
    end subroutine

    subroutine report_radial_issue(issue,iteration,update)
        use radial_status, only: radial_issue
        use scf_issue_output, only: write_issue
        use scf_iteration_state, only: radial_solution_methods
        type(radial_issue), intent(in) :: issue
        integer, intent(in) :: iteration,update
        integer :: k
        character(256) :: record

        k = issue%orbital
        write(record,'(3a,i0,4a,4(a,i0))') "SCF radial_failure orbital=",trim(orbital_label(k)), &
            " method=",radial_solution_methods(k)," stage=",trim(issue%stage)," reason=",trim(issue%reason), &
            " rank=",issue%rank," iter=",iteration," update=",update," point=",issue%point
        call write_issue(trim(record))
        flush(output_unit)
    end subroutine

    subroutine report_trial_failure(orbital,method)
        type(terminal_report) :: report
        integer, intent(in) :: orbital,method
        character(64) :: message

        write(message,'(3a,i0)') "Orbital ",trim(orbital_label(orbital))," failed with method ",method
        if (method==1) then
            call report%warning(stage_scf, trim(message))
        else
            call report_failure(trim(message))
        end if
    end subroutine

    subroutine report_pair(first,second,value)
        integer, intent(in) :: first,second
        real(real64), intent(in) :: value

        write(output_unit,'(6x,a5,1x,a5,t32,es17.9e3)') orbital_label(first),orbital_label(second),value
    end subroutine

    subroutine report_constraints()
        write(output_unit,'(/,a,/,a)') "    Constraints", "      Pair               Lagrange multiplier (Eh)"
    end subroutine

    subroutine report_details()
        use write_csf_weights_interface, only: write_csf_weights
        use scf_iteration_state, only: orbital_occupation_weights
        integer :: i

        call write_csf_weights(.true.)
        write(output_unit,'(/,a)') "    Generalised occupation numbers:"
        write(output_unit,'(4x,3(a5,1x,es13.4e3,4x))') &
            (orbital_label(i),orbital_occupation_weights(i),i=1,orbital_count)
    end subroutine

    subroutine report_mixing(energy)
        real(real64), intent(in) :: energy

        write(output_unit,'(/,a)') "    Energies"
        if (selected_level_count>1) then
            write(output_unit,'(a,es18.10e3,a)') "Weighted average energy of these levels = ",energy," Eh"
        else
            write(output_unit,'(a,es18.10e3,a)') "Weighted average energy: ",energy," Eh"
        end if
    end subroutine

    subroutine report_result(action,iteration,orbital_passed,energy_status,change)
        use scf_stopping, only: write_scf_status,scf_stop_reason, &
            energy_disabled,energy_label,energy_scale
        use scf_iteration_state, only: orbital_self_consistency_errors
        integer, intent(in) :: action,iteration,energy_status
        logical, intent(in) :: orbital_passed
        real(real64), intent(in) :: change
        logical :: frozen
        character(80) :: text
        integer :: worst

        frozen = all(is_orbital_fixed(:orbital_count))
        write(output_unit,'(/,a)') "  SCF result"
        call write_scf_status(action,maximum_scf_iterations,iteration,frozen,orbital_passed,energy_status)
        text = scf_stop_reason(frozen,orbital_passed,energy_status,action)
        call write_field("Stop reason",text)
        write(text,'(i0,a,i0)') iteration," / ",maximum_scf_iterations
        call write_field("Iterations",text)
        if (.not.frozen) then
            worst = maxloc(orbital_self_consistency_errors(:orbital_count),dim=1,mask=.not.is_orbital_fixed(:orbital_count))
            write(text,'(es24.16e3,3a)') orbital_self_consistency_errors(worst)," (",trim(orbital_label(worst)),")"
            call write_field("Max orbital error",adjustl(text))
        end if
        write(text,'(es24.16e3)') working_tolerance
        call write_field("Tolerance",adjustl(text))
        if (energy_status/=energy_disabled) then
            if (iteration>1) then
                write(text,'(es24.16e3,a)') change," Eh"
                call write_field("Energy change",adjustl(text))
            end if
            write(text,'(es24.16e3,3a)') energy_scale*working_tolerance," (",trim(energy_label(energy_status)),")"
            call write_field("Relative limit",adjustl(text))
        end if
    end subroutine

    subroutine report_stop(iteration, orbital_passed, energy_status, action)
        use scf_stopping, only: write_scf_stop
        use scf_iteration_state, only: orbital_self_consistency_errors
        integer, intent(in) :: iteration, energy_status, action
        logical, intent(in) :: orbital_passed

        write(output_unit,'(a)') ""
        call write_scf_stop(iteration,is_orbital_fixed(:orbital_count),orbital_self_consistency_errors(:orbital_count), &
            working_tolerance,orbital_passed,energy_status,action)
    end subroutine report_stop
end module scf_report
