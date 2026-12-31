module run_scf_iterations_interface
    use iso_fortran_env, only: real64,int64
    use scf_sweeps
    use scf_iteration_output, only: write_orbital_heading,write_iteration_heading
    use scf_report, only: report_result,report_details,report_stop,report_failure,report_radial_issue
    use radial_status, only: radial_issue
    use scf_occupations, only: check_occupations
    use scf_stopping, only: valid_scf_tolerance,scf_continue,energy_disabled
    use scf_policy, only: damping_policy
    use solver_memory, only: solver_requirements
    use solver_dimensions, only: davidson_options
    use mixing_file_format, only: close_mixing_stream
    use calculation_file_units, only: mixing_output_unit
    use atomic_calculation_state, only: working_tolerance
    use scf_iteration_state, only: maximum_scf_iterations,orbital_updates_per_scf_iteration,release_scf_workspace
    use angular_contractions, only: release_contractions,begin_density_epoch,reset_density_epochs
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals
    use write_scf_radial_wavefunctions_interface, only: write_scf_radial_wavefunctions
    use finish_summary_interface, only: finish_summary
    use scf_detail, only: detailed_scf
    use scf_stopping, only: scf_converged
    use scf_diagnostics, only: sweep_trace
    use scf_snapshot, only: snapshot_session,report_fields
    use calculation_file_units, only: summary_output_unit
    use memory_ledger, only: memory_object
    use symmetry_block_offsets, only: total_csf_count
    use orbital_csf_basis, only: csf_count
    use debug_output_settings, only: rmcdhf_debug_flags
    use print_radial_wavefunction_interface, only: print_radial_wavefunction
    use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
    use update_scf_mixing_interface, only: update_scf_mixing
    use calculate_lagrange_multipliers_interface, only: calculate_lagrange_multipliers
    use improve_orbital_interface, only: improve_orbital
    use build_orbital_potential_interface, only: build_orbital_potential
    use orbital_csf_basis, only: csf_subshell_occupations
    use solver_memory, only: check_serial_solver
    use solver_profile, only: solver_now,record_solver_stage,solver_profile_enabled
    use csf_occupation_storage, only: occupation_storage
    implicit none (type, external)
    private
    public :: run_scf_iterations
contains
    subroutine run_scf_iterations(eol,path,options,snapshots,sort_by_error)
        logical, intent(in) :: eol,sort_by_error
        character(*) :: path
        type(davidson_options), intent(in) :: options
        type(scf_sweep) :: sweep
        type(radial_issue) :: issue
        integer :: iteration,i,orbital,extra,limit
        type(snapshot_session), intent(inout) :: snapshots
        type(sweep_trace) :: trace
        type(memory_object) :: mixing
        real(real64) :: iteration_started,started
        integer, parameter :: mpi_rank=0

        if (merge(0,-1,valid_scf_tolerance(working_tolerance))<0) then
            call report_failure("Invalid tolerance")
            error stop "SCF stop reason=invalid-tolerance"
        end if
        call reset_density_epochs()
        call initialize_sweeps(sweep,eol)
        trace%samples=snapshots%capture/=""
        if (eol) then
            call check_serial_solver(solver_requirements(stage="mixing", &
                assembly=mixing_bytes()),0)
            call mixing%request("mixing",mpi_rank,0,mixing_bytes())
            call allocate_mixing(.false.)
            call mixing%acquire(0,promised=mixing_bytes())
        end if
        call initialize_potentials(0)
        if (.not.eol.and.allocated(snapshots%shards)) error stop "SCF snapshots require EOL"
        if (snapshots%replay/="") then
            call snapshots%restore()
            call mixing%touch()
            call update_scf_mixing(sweep%energy)
            call snapshots%check_density()
            if (snapshots%assess) then
                call solve_hamiltonian_blocks(.true.,options,snapshots%iteration,assess=.true.)
                csf_count=total_csf_count
            end if
            call report_fields(mpi_rank,snapshots%reverse,calculate_lagrange_multipliers, &
                build_orbital_potential,snapshots%assess)
            call release_contractions("assessment")
            if (mpi_rank==0) close(summary_output_unit)
            call release_scf_workspace(eol)
            call mixing%release()
            if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
            call occupation_storage%release()
            return
        end if
        if (eol) then
            started=solver_now()
            call solve_hamiltonian_blocks(.true.,options,sweep%iteration)
            if (solver_profile_enabled()) call record_solver_stage("solve_hamiltonian_blocks",0,0,0, &
                solver_now()-started,source="initial")
            call mixing%touch()
            started=solver_now()
            call update_scf_mixing(sweep%energy)
            if (solver_profile_enabled()) call record_solver_stage("update_scf_mixing",0,0,0, &
                solver_now()-started,source="initial")
            call sweep%evaluate_energy()
            if (sweep%energy_status<0) then
                call report_failure("Invalid energy")
                error stop "SCF stop reason=invalid-energy"
            end if
            if (mpi_rank==0.and..not.sweep%frozen) call sweep%control%monitor_cycle(0,sweep%energy)
            if (detailed_scf.and.mpi_rank==0) call trace%levels(sweep%energy)
        else
            call begin_density_epoch()
        end if

        do iteration=1,maximum_scf_iterations
            sweep%iteration=iteration
            iteration_started=solver_now()
            trace%iteration=iteration
            trace%update=0
            call check_occupations(issue)
            if (issue%stage/="") then
                if (mpi_rank==0) call report_radial_issue(issue,iteration,0)
                if (mpi_rank==0) call report_failure("Invalid varied orbital occupation")
                error stop "Invalid varied orbital occupation"
            end if
            if (detailed_scf.and.mpi_rank==0) call trace%start(iteration)
            if (mpi_rank==0) call write_iteration_heading(iteration)
            started=solver_now()
            call calculate_lagrange_multipliers(eol)
            if (solver_profile_enabled()) call record_solver_stage("lagrange_multipliers",0,0,0, &
                solver_now()-started,source="iteration")
            if (mpi_rank==0.and.iteration==1) call snapshots%publish(0)
            if (mpi_rank==0.and..not.sweep%frozen) call write_orbital_heading()
            do i=1,size(sweep%varied)
                orbital=sweep%varied(i)
                started=solver_now()
                call improve_orbital(eol,orbital,sort_by_error,trace,sweep%control)
                if (solver_profile_enabled()) call record_solver_stage("orbital_update",0,orbital,0, &
                    solver_now()-started,source="iteration")
            end do
            if (detailed_scf.and.mpi_rank==0) trace%extra=.true.
            limit=max(0,orbital_updates_per_scf_iteration)
            do extra=0,limit
                orbital=next_extra()
                if (orbital<0) then
                    call report_failure("Invalid orbital")
                    error stop "SCF stop reason=invalid-orbital"
                end if
                sweep%orbital_passed=orbital==0
                if (sweep%orbital_passed.or.extra==limit) exit
                started=solver_now()
                call improve_orbital(eol,orbital,sort_by_error,trace,sweep%control)
                if (solver_profile_enabled()) call record_solver_stage("extra_orbital_update",0,orbital,0, &
                    solver_now()-started,source="iteration")
            end do
            if (rmcdhf_debug_flags(24).and.mpi_rank==0) call print_radial_wavefunction(0)
            if (.not.enforce_orbital_orthogonality) then
                started=solver_now()
                call orthogonalize_radial_orbitals()
                if (solver_profile_enabled()) call record_solver_stage("orthogonalize_radials",0,0,0, &
                    solver_now()-started,source="iteration")
            end if
            if (mpi_rank==0) then
                started=solver_now()
                call write_scf_radial_wavefunctions(path)
                if (solver_profile_enabled()) call record_solver_stage("write_wavefunctions",0,0,0, &
                    solver_now()-started,source="iteration")
            end if
            if (eol) then
                call release_contractions("solve")
                started=solver_now()
                call solve_hamiltonian_blocks(.false.,options,sweep%iteration)
                if (solver_profile_enabled()) call record_solver_stage("solve_hamiltonian_blocks",0,0,0, &
                    solver_now()-started,source="iteration")
                started=solver_now()
                call update_scf_mixing(sweep%energy)
                if (solver_profile_enabled()) call record_solver_stage("update_scf_mixing",0,0,0, &
                    solver_now()-started,source="iteration")
                call sweep%evaluate_energy()
                if (sweep%energy_status<0) then
                    call report_failure("Invalid energy")
                    error stop "SCF stop reason=invalid-energy"
                end if
                if (detailed_scf.and.mpi_rank==0) call trace%levels(sweep%energy)
                if (mpi_rank==0) call snapshots%publish(iteration)
            end if
            call sweep%decide()
            if (sweep%action<0) then
                call report_failure("Invalid decision")
                error stop "SCF stop reason=invalid-decision"
            end if
            if (detailed_scf.and.mpi_rank==0) &
                call trace%finish(sweep%orbital_passed,sweep%energy_status,sweep%streak,sweep%action)
            if (sweep%action==scf_continue.and.damping_policy=="adaptive") then
                if (mpi_rank==0) call sweep%control%finish_sweep(iteration,working_tolerance)
            end if
            if (mpi_rank==0.and.eol.and..not.sweep%frozen) call sweep%control%monitor_cycle(iteration,sweep%energy)
            if (solver_profile_enabled()) call record_solver_stage("scf_iteration",0,0,0, &
                solver_now()-iteration_started,source="iteration")
            if (sweep%action==scf_continue) cycle
            if (mpi_rank==0) then
                call report_result(sweep%action,iteration,sweep%orbital_passed,sweep%energy_status,sweep%change)
                if (sweep%energy_status/=energy_disabled.and..not.detailed_scf) call report_details()
                call report_stop(iteration,sweep%orbital_passed,sweep%energy_status,sweep%action)
            end if
            if (snapshots%capture/="") then
                call report_fields(mpi_rank,.false.,calculate_lagrange_multipliers,build_orbital_potential)
            end if
            if (sweep%action==scf_converged.and.rmcdhf_debug_flags(25).and..not.rmcdhf_debug_flags(24).and.mpi_rank==0) &
                call print_radial_wavefunction(0)
            exit
        end do
        call release_contractions("scf_end")
        call close_mixing_stream(mixing_output_unit)
        call finish_summary()
        call release_scf_workspace(eol)
        call mixing%release()
        if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
        call occupation_storage%release()
    end subroutine
end module run_scf_iterations_interface
