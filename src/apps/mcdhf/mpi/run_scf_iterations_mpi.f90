! Coordinate the distributed Hamiltonian solve and successive orbital updates.
module run_scf_iterations_mpi_interface
    use scf_iteration_output, only: write_orbital_heading, write_iteration_heading
    use scf_report, only: report_result, report_failure, report_radial_issue
    use radial_status, only: radial_issue
    use scf_occupations, only: check_occupations
    implicit none (type, external)

    ! Module interface
    private
    public :: run_scf_iterations_mpi
contains

    subroutine run_scf_iterations_mpi(extended_optimal_level, output_wavefunction_path, options,snapshots,sort_by_self_consistency)
        ! Module dependencies
        use scf_stopping, only: scf_energy_test, energy_disabled, valid_scf_tolerance, &
            decide_scf_action, scf_continue, scf_converged, scf_limit
        use scf_policy, only: detailed_scf, stopping_mode, damping_policy, correlation_phase
        use scf_phase_probe_mpi, only: configure_probes, probe_update
        use scf_damping_control, only: damping_control
        use scf_diagnostics, only: sweep_trace
        use scf_snapshot, only: snapshot_session, report_fields
        use calculation_file_units, only: summary_output_unit
        use build_orbital_potential_mpi_interface, only: build_orbital_potential_mpi
        use solver_memory, only: solver_requirements
        use mpi_solver_memory, only: check_mpi_solver
        use memory_ledger, only: memory_object
        use solver_dimensions, only: block_offsets, davidson_options
        use mixing_file_format, only: close_mixing_stream
        use mpi_io_errors, only: abort_input_mpi, fail_input_io_mpi
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: int64, real64
        use atomic_calculation_state, only: working_tolerance, selected_level_count
        use scf_iteration_state, only: maximum_scf_iterations, orbital_updates_per_scf_iteration
        use debug_output_settings, only: rmcdhf_debug_flags
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use fixed_orbital_flags, only: is_orbital_fixed
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            symmetry_block_count
        use angular_contractions, only: release_contractions, begin_density_epoch, reset_density_epochs
        use mpi_f08, only: mpi_comm
        use mpi_memory_budget, only: open_memory_domain, close_memory_domain
        use contraction_budget, only: policy, density_policy
        use mcp_density_contractions, only: plan_density_epoch
        use rmcdhf_mcp_io, only: mcp_now, profile_stage
        use mpi_state, only: mpi_rank, mpi_bcast, mpi_integer, mpi_comm_world, mpi_success
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block
        use orbital_csf_basis, only: csf_count, orbital_count
        use mpi_shared_csf_descriptors, only: release_shared_csf
        use scf_orbital_order, only: orbital_update_order
        use scf_iteration_state, only: reset_scf_history, release_scf_workspace
        use scf_iteration_state, only: orbital_self_consistency_errors, direct_coefficient_capacity, &
            exchange_coefficient_capacity, y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, &
            y_potential_coefficients, direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use scf_orthogonality_control, only: enforce_orbital_orthogonality

        ! Procedure interfaces
        use solve_hamiltonian_blocks_mpi_interface, only: solve_hamiltonian_blocks_mpi
        use update_scf_mixing_mpi_interface, only: update_scf_mixing_mpi
        use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi
        use improve_orbital_mpi_interface, only: improve_orbital_mpi,merge_direct_coefficients, &
            sync_issue,abort_radial_update
        use find_least_consistent_orbital_interface, only: find_least_consistent_orbital
        use print_radial_wavefunction_interface, only: print_radial_wavefunction

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        ! Procedure interfaces
        use write_scf_radial_wavefunctions_interface, only: write_scf_radial_wavefunctions
        use finish_summary_interface, only: finish_summary
        implicit none (type, external)

        ! Arguments
        type(snapshot_session), intent(inout) :: snapshots
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: extended_optimal_level
        character  :: output_wavefunction_path*(*)

        ! Local declarations
        type(mpi_comm) :: cache_domain
        integer :: storage_status, report_mode
        integer :: orbital_index, invalid_block, scf_iteration, orbital_update_index, extra_orbital_update, &
            & least_consistent_orbital
        real(real64) :: iteration_started, orbital_started
        real(real64) :: weighted_average_energy, previous_weighted_average_energy, maximum_orbital_damping
        type(memory_object) :: mixing
        type(sweep_trace) :: trace
        integer, allocatable :: phase_sites(:,:)
        type(radial_issue) :: issue
        type(damping_control) :: control
        integer :: damping_status
        integer :: energy_status, extra_updates, streak, action
        logical :: frozen
        logical :: orbital_passed, first_davidson_solve
        logical, intent(in) :: sort_by_self_consistency
        real(real64) :: energy_change
        ! Use a fresh Davidson starting basis for the first solve.
        call agree_scf_action(merge(0,-1,valid_scf_tolerance(working_tolerance)), 0, "tolerance")
        call reset_density_epochs(parallel=.true.)
        call open_memory_domain(cache_domain,report_mode,policy%mode,policy%cap,merge(1,0,density_policy == "direct"))
        call reset_scf_history()
        trace%samples = snapshots%capture/=""
        if (correlation_phase=="overlap".and.(.not.extended_optimal_level.or..not.enforce_orbital_orthogonality)) then
            call fail_input_io_mpi(0,-1,"Overlap phase requires EOL with per-update orthogonalization")
        end if
        frozen = all(is_orbital_fixed(:orbital_count))
        call configure_probes(phase_sites,pack(orbital_update_order(:orbital_count), &
            .not.is_orbital_fixed(orbital_update_order(:orbital_count))),maximum_scf_iterations, &
            extended_optimal_level.and.detailed_scf.and.snapshots%replay=="")
        streak = 0
        action = scf_limit
        orbital_passed = .false.
        first_davidson_solve = .true.

        total_csf_count = csf_count

        ! Allocate and fill in auxiliary arrays

        allocate(csf_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate csf_offsets_by_block"
        allocate(eigenvalue_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate eigenvalue_offsets_by_block"
        allocate(mixing_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate mixing_offsets_by_block"
        allocate(mean_energy_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate mean_energy_by_block"

        call block_offsets(csf_counts_by_block(1:symmetry_block_count), eigenvector_counts_by_block, &
            mixing_coefficient_storage_size, invalid_block, csf_offsets_by_block, eigenvalue_offsets_by_block, &
            mixing_offsets_by_block)
        if (invalid_block < 0) call fail_input_io_mpi(0,-1,"MCDHF block count mismatch for mixing offsets")
        if (invalid_block > 0) call fail_input_io_mpi(0,-1,"Invalid MCDHF mixing offsets")

        if (extended_optimal_level) then
            call check_mpi_solver(solver_requirements(stage='mixing', &
                assembly=8_int64*mixing_coefficient_storage_size+16_int64*selected_level_count),0)
            call mixing%request('mixing',mpi_rank,0,8_int64*mixing_coefficient_storage_size+8_int64*selected_level_count)
            allocate(shifted_eigenvalues(selected_level_count))
            allocate(csf_mixing_coefficients(mixing_coefficient_storage_size))
            call mixing%acquire(0,promised=8_int64*mixing_coefficient_storage_size+8_int64*selected_level_count)
            allocate(level_two_j_plus_one(selected_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate level_two_j_plus_one"
            allocate(level_parity_signs(selected_level_count), stat=storage_status)
            if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate level_parity_signs"
        end if

        direct_coefficient_capacity = 64
        exchange_coefficient_capacity = 64
        y_potential_coefficient_capacity = 64
        ! Initialize potential workspaces on every rank.
        allocate(direct_orbital_indices(direct_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate direct_orbital_indices"
        allocate(direct_coefficients(direct_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate direct_coefficients"
        allocate(exchange_coefficient_labels(exchange_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate exchange_coefficient_labels"
        allocate(exchange_coefficients(exchange_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate exchange_coefficients"
        allocate(y_potential_coefficient_labels(y_potential_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate y_potential_coefficient_labels"
        allocate(y_potential_coefficients(y_potential_coefficient_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations_mpi: cannot allocate y_potential_coefficients"

        ! For (E)OL calculations, determine the level energies and
        ! mixing coefficients

        ! Use a fresh Davidson starting basis for the first solve.
        energy_change = 0.0_real64
        previous_weighted_average_energy = 0.0_real64
        energy_status = energy_disabled
        if (.not.extended_optimal_level.and.allocated(snapshots%shards)) error stop "SCF snapshots require EOL"
        if (snapshots%replay/="") then
            call snapshots%restore()
            call mixing%touch()
            call update_scf_mixing_mpi(weighted_average_energy)
            call snapshots%check_density()
            if (snapshots%assess) then
                call solve_hamiltonian_blocks_mpi(.true.,options,snapshots%iteration,assess=.true.)
                csf_count = total_csf_count
            end if
            call plan_density_epoch(cache_domain)
            call report_fields(mpi_rank,snapshots%reverse,calculate_lagrange_multipliers_mpi, &
                build_orbital_potential_mpi,snapshots%assess,merge_direct_coefficients)
            call release_contractions("assessment")
            if (mpi_rank==0) close(summary_output_unit)
            call release_scf_workspace(extended_optimal_level)
            call mixing%release()
            call close_memory_domain(cache_domain)
            deallocate(level_two_j_plus_one,level_parity_signs)
            call release_shared_csf()
            return
        end if
        if (extended_optimal_level) then
            call solve_hamiltonian_blocks_mpi (first_davidson_solve,options,0)
            call mixing%touch()
            call update_scf_mixing_mpi (weighted_average_energy)
            energy_status = scf_energy_test(0, weighted_average_energy, previous_weighted_average_energy, working_tolerance)
            call agree_scf_action(energy_status, 0, "energy")
            if (mpi_rank==0.and..not.frozen) call control%monitor_cycle(0,weighted_average_energy)
            if (detailed_scf .and. mpi_rank==0) call trace%levels(weighted_average_energy)
        else
            call begin_density_epoch()
        end if
        first_davidson_solve = .false.
        do scf_iteration = 1, maximum_scf_iterations
            ! EAL retains one density epoch. EOL updates the mixing after every solve.
            if (scf_iteration == 1 .or. extended_optimal_level) call plan_density_epoch(cache_domain)
            iteration_started = mcp_now()
            trace%iteration = scf_iteration
            trace%update = 0
            call check_occupations(issue)
            call sync_issue(issue)
            if (issue%stage/="") then
                if (mpi_rank==0) call report_radial_issue(issue,scf_iteration,0)
                if (mpi_rank==0) call report_failure("Invalid varied orbital occupation")
                call abort_radial_update()
            end if
            if (detailed_scf .and. mpi_rank==0) call trace%start(scf_iteration)
            if (mpi_rank == 0) call write_iteration_heading(scf_iteration)

            ! Update the Lagrange multipliers using the current orbital occupations.

            call calculate_lagrange_multipliers_mpi (extended_optimal_level)

            if (mpi_rank==0.and.scf_iteration==1) call snapshots%publish(0)

            ! Improve all orbitals in turn

            maximum_orbital_damping = 0.0_real64
            if (mpi_rank == 0.and..not.frozen) call write_orbital_heading()
            do orbital_index = 1, orbital_count
                orbital_update_index = orbital_update_order(orbital_index)
                if (is_orbital_fixed(orbital_update_index)) cycle
                orbital_started = mcp_now()
                if (allocated(phase_sites)) call probe_update(phase_sites,scf_iteration,trace%update+1,orbital_update_index)
                call improve_orbital_mpi (extended_optimal_level, orbital_update_index, sort_by_self_consistency, &
                    & maximum_orbital_damping,trace,control)
                call profile_stage("orbital_update",orbital_update_index,0,orbital_started)
            end do
            ! An improvement may reduce the next sweep's budget. Keep this sweep's bound fixed.
            if (detailed_scf .and. mpi_rank==0) trace%extra = .true.
            extra_updates = max(0,orbital_updates_per_scf_iteration)
            call agree_scf_action(extra_updates, scf_iteration, "update-count")
            do extra_orbital_update = 0, extra_updates
                call find_least_consistent_orbital(least_consistent_orbital)
                if (least_consistent_orbital > 0) then
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) &
                        least_consistent_orbital = 0
                end if
                ! With no update left only the pass/fail decision must agree.
                if (extra_orbital_update == extra_updates) least_consistent_orbital = min(1,least_consistent_orbital)
                call agree_scf_action(least_consistent_orbital, scf_iteration, "orbital")
                orbital_passed = least_consistent_orbital == 0
                if (orbital_passed .or. extra_orbital_update == extra_updates) exit
                orbital_started = mcp_now()
                call improve_orbital_mpi (extended_optimal_level, least_consistent_orbital, sort_by_self_consistency, &
                    & maximum_orbital_damping,trace,control)
                call profile_stage("extra_orbital_update",least_consistent_orbital,0,orbital_started)
            end do
            if (rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)

            ! Orthogonalize after the orbital sweep when per-orbital orthogonality enforcement is disabled.
            if (.not.enforce_orbital_orthogonality) call orthogonalize_radial_orbitals

            ! Write this iteration's radial wavefunctions to the selected output path.

            if (mpi_rank == 0) call write_scf_radial_wavefunctions (output_wavefunction_path)

            if (extended_optimal_level) then
                call release_contractions("solve")
                call solve_hamiltonian_blocks_mpi(first_davidson_solve,options,scf_iteration)
                call update_scf_mixing_mpi (weighted_average_energy)
                energy_status = scf_energy_test(scf_iteration, weighted_average_energy, &
                    previous_weighted_average_energy, working_tolerance)
                call agree_scf_action(energy_status, scf_iteration, "energy")
                if (detailed_scf .and. mpi_rank==0) call trace%levels(weighted_average_energy)
                if (mpi_rank==0) call snapshots%publish(scf_iteration)
                if (scf_iteration>1) energy_change = weighted_average_energy-previous_weighted_average_energy
                previous_weighted_average_energy = weighted_average_energy
            end if
            call decide_scf_action(stopping_mode,frozen,orbital_passed,energy_status,scf_iteration, &
                maximum_scf_iterations,streak,action)
            call agree_scf_action(action,scf_iteration,"decision")
            if (detailed_scf .and. mpi_rank==0) call trace%finish(orbital_passed,energy_status,streak,action)
            if (action==scf_continue .and. damping_policy=="adaptive") then
                if (mpi_rank==0) call control%finish_sweep(scf_iteration,working_tolerance)
                call mpi_bcast(control%mode,1,mpi_integer,0,mpi_comm_world,damping_status)
                if (damping_status /= mpi_success) call abort_input_mpi()
            end if
            if (mpi_rank==0.and.extended_optimal_level.and..not.frozen) &
                call control%monitor_cycle(scf_iteration,weighted_average_energy)
            call profile_stage("scf_iteration",0,0,iteration_started)
            if (action==scf_continue) cycle
            if (mpi_rank==0) call report_result(action,scf_iteration,orbital_passed,energy_status,energy_change)
            if (snapshots%capture/="") then
                call plan_density_epoch(cache_domain)
                call report_fields(mpi_rank,.false.,calculate_lagrange_multipliers_mpi, &
                    build_orbital_potential_mpi)
            end if
            if (action/=scf_converged) exit
            if (rmcdhf_debug_flags(25) .and. .not.rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)
            exit

        end do

        call release_contractions("scf_end")
        call close_memory_domain(cache_domain)

        if (mpi_rank == 0) then
            call close_mixing_stream(mixing_output_unit, abort_input_mpi)
        end if
        if (mpi_rank == 0) call finish_summary
        ! Deallocate storage
        call release_scf_workspace(extended_optimal_level)
        call mixing%release()
        if (extended_optimal_level) deallocate(level_two_j_plus_one,level_parity_signs)
        call release_shared_csf()

        return
    end subroutine run_scf_iterations_mpi

    ! Check both extrema in a single collective before changing the sequence of MPI calls.
    subroutine agree_scf_action(action, iteration, stage)
        use, intrinsic :: iso_fortran_env, only: error_unit
        use mpi_state, only: mpi_rank, mpi_allreduce, mpi_min, mpi_integer, mpi_comm_world, mpi_success, mpi_barrier
        use mpi_io_errors, only: abort_input_mpi
        integer, intent(in) :: action, iteration
        character(*), intent(in) :: stage
        integer :: bounds(2), status

        call mpi_allreduce([action,-action],bounds,2,mpi_integer,mpi_min,mpi_comm_world,status)
        if (status /= mpi_success) call abort_input_mpi()
        if (bounds(1) >= 0 .and. bounds(1) == -bounds(2)) return
        if (mpi_rank == 0) then
            if (bounds(1) < 0) then
                call report_failure("Invalid "//trim(stage))
                write(error_unit,'(3a,i0)') "SCF stop reason=invalid-",stage," iteration=",iteration
            else
                call report_failure("Inconsistent "//trim(stage))
                write(error_unit,'(3a,i0)') "SCF stop reason=inconsistent-",stage," iteration=",iteration
            end if
            flush(error_unit)
        end if
        ! Let rank zero finish the diagnostic before any worker aborts.
        call mpi_barrier(mpi_comm_world,status)
        call abort_input_mpi()
    end subroutine agree_scf_action
end module run_scf_iterations_mpi_interface
