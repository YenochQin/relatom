module run_scf_iterations_mpi_interface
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
    use solve_hamiltonian_blocks_mpi_interface, only: solve_hamiltonian_blocks_mpi
    use update_scf_mixing_mpi_interface, only: update_scf_mixing_mpi
    use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi
    use improve_orbital_mpi_interface, only: improve_orbital_mpi,sync_issue,abort_radial_update, merge_direct_coefficients
    use build_orbital_potential_mpi_interface, only: build_orbital_potential_mpi
    use mpi_state, only: mpi_comm,mpi_rank,mpi_bcast,mpi_integer,mpi_comm_world,mpi_success
    use scf_agreement, only: agree_scf_action
    use atomic_calculation_state, only: selected_level_count
    use level_symmetry_metadata, only: level_two_j_plus_one,level_parity_signs
    use mpi_solver_memory, only: check_mpi_solver
    use mpi_io_errors, only: abort_input_mpi
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use contraction_budget, only: policy,density_policy
    use mcp_density_contractions, only: plan_density_epoch
    use mpi_memory_budget, only: open_memory_domain,close_memory_domain
    use scf_phase_probe_mpi, only: configure_probes,probe_update
    use rmcdhf_mcp_io, only: mcp_now,profile_stage
    implicit none (type, external)
    private
    public :: run_scf_iterations_mpi
contains
    subroutine run_scf_iterations_mpi(eol,path,options,snapshots,sort_by_error)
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
        type(mpi_comm) :: domain
        integer :: status
        integer, allocatable :: phase_sites(:,:)
        integer :: report_mode

        call agree_scf_action(merge(0,-1,valid_scf_tolerance(working_tolerance)),sweep%iteration,"tolerance")
        call reset_density_epochs(parallel=.true.)
        call open_memory_domain(domain,report_mode,policy%mode,policy%cap,merge(1,0,density_policy=="direct"))
        call initialize_sweeps(sweep,eol,abort_input_mpi)
        trace%samples=snapshots%capture/=""
        call configure_probes(phase_sites,sweep%varied,maximum_scf_iterations,eol.and.detailed_scf.and.snapshots%replay=="")
        if (eol) then
            call check_mpi_solver(solver_requirements(stage="mixing", &
                assembly=mixing_bytes()+8_int64*selected_level_count),0)
            call mixing%request("mixing",mpi_rank,0,mixing_bytes())
            call allocate_mixing(.true.,abort_input_mpi)
            call mixing%acquire(0,promised=mixing_bytes())
        end if
        call initialize_potentials(64,abort_input_mpi)
        if (.not.eol.and.allocated(snapshots%shards)) error stop "SCF snapshots require EOL"
        if (snapshots%replay/="") then
            call snapshots%restore()
            call mixing%touch()
            call update_scf_mixing_mpi(sweep%energy)
            call snapshots%check_density()
            if (snapshots%assess) then
                call solve_hamiltonian_blocks_mpi(.true.,options,snapshots%iteration,assess=.true.)
                csf_count=total_csf_count
            end if
            call plan_density_epoch(domain)
            call report_fields(mpi_rank,snapshots%reverse,calculate_lagrange_multipliers_mpi, &
                build_orbital_potential_mpi,snapshots%assess,merge_direct_coefficients)
            call release_contractions("assessment")
            call close_memory_domain(domain)
            if (mpi_rank==0) close(summary_output_unit)
            call release_scf_workspace(eol)
            call mixing%release()
            if (eol) deallocate(level_two_j_plus_one,level_parity_signs)
            call release_shared_csf()
            return
        end if
        if (eol) then
            call solve_hamiltonian_blocks_mpi(.true.,options,sweep%iteration)
            call mixing%touch()
            call update_scf_mixing_mpi(sweep%energy)
            call sweep%evaluate_energy()
            call agree_scf_action(sweep%energy_status,sweep%iteration,"energy")
            if (mpi_rank==0.and..not.sweep%frozen) call sweep%control%monitor_cycle(0,sweep%energy)
            if (detailed_scf.and.mpi_rank==0) call trace%levels(sweep%energy)
        else
            call begin_density_epoch()
        end if

        do iteration=1,maximum_scf_iterations
            sweep%iteration=iteration
            if (iteration==1.or.eol) call plan_density_epoch(domain)
            iteration_started=mcp_now()
            trace%iteration=iteration
            trace%update=0
            call check_occupations(issue)
            call sync_issue(issue)
            if (issue%stage/="") then
                if (mpi_rank==0) call report_radial_issue(issue,iteration,0)
                if (mpi_rank==0) call report_failure("Invalid varied orbital occupation")
                call abort_radial_update()
            end if
            if (detailed_scf.and.mpi_rank==0) call trace%start(iteration)
            if (mpi_rank==0) call write_iteration_heading(iteration)
            call calculate_lagrange_multipliers_mpi(eol)
            if (mpi_rank==0.and.iteration==1) call snapshots%publish(0)
            if (mpi_rank==0.and..not.sweep%frozen) call write_orbital_heading()
            do i=1,size(sweep%varied)
                orbital=sweep%varied(i)
                if (allocated(phase_sites)) call probe_update(phase_sites,iteration,trace%update+1,orbital)
                started=mcp_now()
                call improve_orbital_mpi(eol,orbital,sort_by_error,trace,sweep%control)
                call profile_stage("orbital_update",orbital,0,started)
            end do
            if (detailed_scf.and.mpi_rank==0) trace%extra=.true.
            limit=max(0,orbital_updates_per_scf_iteration)
            call agree_scf_action(limit,sweep%iteration,"update-count")
            do extra=0,limit
                orbital=next_extra()
                if (extra==limit) orbital=min(1,orbital)
                call agree_scf_action(orbital,sweep%iteration,"orbital")
                sweep%orbital_passed=orbital==0
                if (sweep%orbital_passed.or.extra==limit) exit
                started=mcp_now()
                call improve_orbital_mpi(eol,orbital,sort_by_error,trace,sweep%control)
                call profile_stage("extra_orbital_update",orbital,0,started)
            end do
            if (rmcdhf_debug_flags(24).and.mpi_rank==0) call print_radial_wavefunction(0)
            if (.not.enforce_orbital_orthogonality) then
                call orthogonalize_radial_orbitals()
            end if
            if (mpi_rank==0) then
                call write_scf_radial_wavefunctions(path)
            end if
            if (eol) then
                call release_contractions("solve")
                call solve_hamiltonian_blocks_mpi(.false.,options,sweep%iteration)
                call update_scf_mixing_mpi(sweep%energy)
                call sweep%evaluate_energy()
                call agree_scf_action(sweep%energy_status,sweep%iteration,"energy")
                if (detailed_scf.and.mpi_rank==0) call trace%levels(sweep%energy)
                if (mpi_rank==0) call snapshots%publish(iteration)
            end if
            call sweep%decide()
            call agree_scf_action(sweep%action,sweep%iteration,"decision")
            if (detailed_scf.and.mpi_rank==0) &
                call trace%finish(sweep%orbital_passed,sweep%energy_status,sweep%streak,sweep%action)
            if (sweep%action==scf_continue.and.damping_policy=="adaptive") then
                if (mpi_rank==0) call sweep%control%finish_sweep(iteration,working_tolerance)
                call mpi_bcast(sweep%control%mode,1,mpi_integer,0,mpi_comm_world,status)
                if (status/=mpi_success) call abort_input_mpi()
            end if
            if (mpi_rank==0.and.eol.and..not.sweep%frozen) call sweep%control%monitor_cycle(iteration,sweep%energy)
            call profile_stage("scf_iteration",0,0,iteration_started)
            if (sweep%action==scf_continue) cycle
            if (mpi_rank==0) then
                call report_result(sweep%action,iteration,sweep%orbital_passed,sweep%energy_status,sweep%change)
                if (sweep%energy_status/=energy_disabled.and..not.detailed_scf) call report_details()
                call report_stop(iteration,sweep%orbital_passed,sweep%energy_status,sweep%action)
            end if
            if (snapshots%capture/="") then
                call plan_density_epoch(domain)
                call report_fields(mpi_rank,.false.,calculate_lagrange_multipliers_mpi,build_orbital_potential_mpi)
            end if
            if (sweep%action==scf_converged.and.rmcdhf_debug_flags(25).and..not.rmcdhf_debug_flags(24).and.mpi_rank==0) &
                call print_radial_wavefunction(0)
            exit
        end do
        call release_contractions("scf_end")
        call close_memory_domain(domain)
        if (mpi_rank==0) then
            call close_mixing_stream(mixing_output_unit,abort_input_mpi)
            call finish_summary()
        end if
        call release_scf_workspace(eol)
        call mixing%release()
        if (eol) deallocate(level_two_j_plus_one,level_parity_signs)
        call release_shared_csf()
    end subroutine
end module run_scf_iterations_mpi_interface
