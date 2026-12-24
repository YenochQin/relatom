! Shared terminal report. Call on rank zero only, never on an answer or summary unit.
module scf_report
    use iso_fortran_env, only: real64, output_unit
    use run_timer, only: write_run_stage
    use terminal_output, only: write_field
    use scf_policy, only: detailed_scf, write_scf_policy
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels
    use atomic_calculation_state, only: selected_level_count, maximum_scf_iterations, working_tolerance
    use fixed_orbital_flags, only: is_orbital_fixed
    implicit none (type, external)
    private
    public :: report_radial_issue
    public :: report_trial_failure, report_failure, orbital_label
    public :: report_input, report_output, report_mixing, report_result, report_constraints, report_pair
    character(*), parameter :: input_stage="Input", angular_stage="Spin-angular coefficients", &
        scf_stage="Self-consistent field iterations", output_stage="Output"
contains
    function orbital_label(i) result(label)
        integer, intent(in) :: i
        character(5) :: label

        write(label,'(i0,a)') orbital_principal_n(i),trim(orbital_symmetry_labels(i))
    end function

    subroutine report_input(state,csf,header,initial,angular,options,eol,replay)
        use solver_dimensions, only: davidson_options
        use hamiltonian_symmetry_blocks, only: symmetry_block_count,csf_counts_by_block
        use radial_grid_state, only: radial_point_count,transformed_grid_step
        use radial_origin_blocks, only: origin_relative_tolerance
        use radial_difference_coefficients, only: scf_origin_last
        use scf_orbital_order, only: orbital_update_order
        character(*), intent(in) :: state,csf,header,initial,angular
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: eol,replay
        character(80) :: value
        character(:), allocatable :: varied
        integer :: i,j

        call write_run_stage(input_stage)
        call write_field("State",state)
        call write_field("CSF file",csf)
        call write_field("CSF header",header)
        call write_field("Initial orbitals",initial)
        write(value,'(i0,a,es12.5e3)') radial_point_count," points, H = ",transformed_grid_step
        call write_field("Radial grid",value)
        write(value,'(a,i0,a,es12.5e3)') "DEFCOR 8, T",scf_origin_last,", origin tolerance ",origin_relative_tolerance
        call write_field("Radial solver",value)
        write(value,'(i0)') maximum_scf_iterations
        call write_field("Max iterations",value)
        write(value,'(es24.16e3)') working_tolerance
        call write_field("Working tolerance",adjustl(value))
        varied = ""
        do j=1,orbital_count
            i = orbital_update_order(j)
            if (is_orbital_fixed(i)) cycle
            varied = varied//" "//trim(orbital_label(i))
        end do
        if (varied=="") varied = "None"
        call write_field("Varied orbitals",adjustl(varied))
        if (eol) then
            write(value,'(i0)') selected_level_count
            call write_field("Selected levels",value)
            write(value,'(a,i0,a,i0)') "direct limit ", options%direct_diagonalization_limit, &
                ", extra columns ", options%extra_subspace_columns
            call write_field("Davidson",value)
            write(value,'(a,i0,a,i0)') "initial order ",options%initial_submatrix_order, &
                ", iterations per root ",options%iterations_per_root
            call write_field("",value)
            call write_scf_policy()
        end if
        call write_run_stage(angular_stage)
        call write_field("Angular data",angular)
        write(value,'(i0)') symmetry_block_count
        call write_field("Symmetry blocks",value)
        write(value,'(i0)') sum(csf_counts_by_block(:symmetry_block_count))
        call write_field("CSF count",value)
        call write_run_stage(scf_stage)
        if (replay) then
            write(output_unit,'(a)') "  Snapshot replay"
        else if (eol) then
            write(output_unit,'(a)') "  Initialization"
        end if
    end subroutine

    subroutine report_output(orbitals,mixing,log_path,summary_path,eol)
        character(*), intent(in) :: orbitals,mixing,log_path,summary_path
        logical, intent(in) :: eol

        call write_run_stage(output_stage)
        call write_field("Orbitals",orbitals)
        if (eol) call write_field("Mixing",mixing)
        call write_field("Log",log_path)
        call write_field("Summary",summary_path)
    end subroutine

    subroutine report_failure(message)
        use iso_fortran_env, only: error_unit
        use terminal_output, only: write_line
        character(*), intent(in) :: message

        write(output_unit,'(/,a,/,a)') "  SCF result", "  Status            Failed"
        flush(output_unit)
        call write_line(error_unit,"Error ["//scf_stage//"] "//message)
        flush(error_unit)
    end subroutine

    subroutine report_radial_issue(issue,iteration,update)
        use radial_status, only: radial_issue
        use scf_iteration_state, only: radial_solution_methods
        type(radial_issue), intent(in) :: issue
        integer, intent(in) :: iteration,update
        integer :: k

        k = issue%orbital
        write(output_unit,'(3a,i0,4a,4(a,i0))') "SCF radial_failure orbital=",trim(orbital_label(k)), &
            " method=",radial_solution_methods(k)," stage=",trim(issue%stage)," reason=",trim(issue%reason), &
            " rank=",issue%rank," iter=",iteration," update=",update," point=",issue%point
        flush(output_unit)
    end subroutine

    subroutine report_trial_failure(orbital,method)
        use iso_fortran_env, only: error_unit
        integer, intent(in) :: orbital,method
        character(64) :: message

        write(message,'(3a,i0)') "Orbital ",trim(orbital_label(orbital))," failed with method ",method
        if (method==1) then
            write(error_unit,'(a)') "Warning ["//scf_stage//"] "//trim(message)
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
        if (detailed_scf) call report_details()
    end subroutine

    subroutine report_result(action,iteration,orbital_passed,energy_status,change)
        use scf_stopping, only: write_scf_status,write_scf_stop,scf_stop_reason, &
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
        if (.not.detailed_scf.and.energy_status/=energy_disabled) call report_details()
        write(output_unit,'(a)') ""
        call write_scf_stop(iteration,is_orbital_fixed(:orbital_count),orbital_self_consistency_errors(:orbital_count), &
            working_tolerance,orbital_passed,energy_status,action)
    end subroutine
end module scf_report
