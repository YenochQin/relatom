! Iterate the Hamiltonian solve and radial orbital updates until the SCF stopping criteria are met.
module run_scf_iterations_interface
    use scf_iteration_output, only: write_orbital_heading, write_iteration_heading
    use rmcdhf_csf_input, only: occupation_storage
    use scf_report, only: report_result, report_failure, report_radial_issue
    use radial_status, only: radial_issue
    use scf_occupations, only: check_occupations
    implicit none (type, external)

    ! Module interface
    private
    public :: run_scf_iterations
contains

    subroutine run_scf_iterations(extended_optimal_level, output_wavefunction_path, options,snapshots,sort_by_self_consistency)
        ! Module dependencies
        use scf_stopping, only: scf_energy_test, energy_disabled, valid_scf_tolerance, &
            decide_scf_action, scf_continue, scf_converged, scf_limit
        use scf_policy, only: detailed_scf, stopping_mode, damping_policy, correlation_phase
        use scf_damping_control, only: damping_control
        use scf_diagnostics, only: sweep_trace
        use scf_snapshot, only: snapshot_session, report_fields
        use calculation_file_units, only: summary_output_unit
        use build_orbital_potential_interface, only: build_orbital_potential
        use solver_memory, only: solver_requirements, check_serial_solver
        use memory_ledger, only: memory_object
        use solver_dimensions, only: block_offsets, davidson_options
        use mixing_file_format, only: close_mixing_stream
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
        use serial_mpi_context, only: mpi_rank
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block
        use orbital_csf_basis, only: csf_count, csf_subshell_occupations, orbital_count
        use scf_orbital_order, only: orbital_update_order
        use scf_iteration_state, only: reset_scf_history, release_scf_workspace
        use scf_iteration_state, only: orbital_self_consistency_errors, direct_coefficient_capacity, &
            exchange_coefficient_capacity, y_potential_coefficient_capacity
        use scf_orthogonality_control, only: enforce_orbital_orthogonality
        use solver_profile, only: solver_now, record_solver_stage, solver_profile_enabled

        ! Procedure interfaces
        use solve_hamiltonian_blocks_interface, only: solve_hamiltonian_blocks
        use update_scf_mixing_interface, only: update_scf_mixing
        use calculate_lagrange_multipliers_interface, only: calculate_lagrange_multipliers
        use improve_orbital_interface, only: improve_orbital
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
        integer :: storage_status
        integer :: orbital_index, invalid_block, scf_iteration, orbital_update_index, extra_orbital_update, &
            & least_consistent_orbital
        real(real64) :: weighted_average_energy, previous_weighted_average_energy, maximum_orbital_damping
        type(memory_object) :: mixing
        type(sweep_trace) :: trace
        type(radial_issue) :: issue
        type(damping_control) :: control
        integer :: energy_status, extra_updates, streak, action
        real(real64) :: iteration_started, call_started
        logical :: frozen
        logical :: orbital_passed, first_davidson_solve
        logical, intent(in) :: sort_by_self_consistency
        real(real64) :: energy_change

        if (.not. valid_scf_tolerance(working_tolerance)) then
            call report_failure("Invalid tolerance")
            error stop "SCF stop reason=invalid-tolerance"
        end if
        call reset_density_epochs()
        call reset_scf_history()
        trace%samples = snapshots%capture/=""
        if (correlation_phase=="overlap".and.(.not.extended_optimal_level.or..not.enforce_orbital_orthogonality)) then
            error stop "Overlap phase requires EOL with per-update orthogonalization"
        end if
        frozen = all(is_orbital_fixed(:orbital_count))
        streak = 0
        action = scf_limit
        orbital_passed = .false.
        total_csf_count = csf_count

        ! Allocate and fill in auxiliary arrays

        allocate(csf_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate csf_offsets_by_block"
        allocate(eigenvalue_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate eigenvalue_offsets_by_block"
        allocate(mixing_offsets_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate mixing_offsets_by_block"
        allocate(mean_energy_by_block(symmetry_block_count), stat=storage_status)
        if (storage_status /= 0) error stop "run_scf_iterations: cannot allocate mean_energy_by_block"

        call block_offsets(csf_counts_by_block(1:symmetry_block_count), eigenvector_counts_by_block, &
            mixing_coefficient_storage_size, invalid_block, csf_offsets_by_block, eigenvalue_offsets_by_block, &
            mixing_offsets_by_block)
        if (invalid_block < 0) error stop "MCDHF block count mismatch for mixing offsets"
        if (invalid_block > 0) error stop "Invalid MCDHF mixing offsets"

        if (extended_optimal_level) then
            call check_serial_solver(solver_requirements(stage='mixing', &
                assembly=8_int64*mixing_coefficient_storage_size+8_int64*selected_level_count),0)
            call mixing%request('mixing',mpi_rank,0,8_int64*mixing_coefficient_storage_size+8_int64*selected_level_count)
            allocate(shifted_eigenvalues(selected_level_count))
            allocate(csf_mixing_coefficients(mixing_coefficient_storage_size))
            call mixing%acquire(0,promised=8_int64*mixing_coefficient_storage_size+8_int64*selected_level_count)

        end if

        direct_coefficient_capacity = 0
        exchange_coefficient_capacity = 0
        y_potential_coefficient_capacity = 0

        ! For (E)OL calculations, determine the level energies and
        ! mixing coefficients

        ! Use a fresh Davidson starting basis for the first solve.
        first_davidson_solve = .true.
        energy_change = 0.0_real64
        previous_weighted_average_energy = 0.0_real64
        energy_status = energy_disabled
        if (.not.extended_optimal_level.and.allocated(snapshots%shards)) error stop "SCF snapshots require EOL"
        if (snapshots%replay/="") then
            call snapshots%restore()
            call mixing%touch()
            call update_scf_mixing(weighted_average_energy)
            call snapshots%check_density()
            if (snapshots%assess) then
                call solve_hamiltonian_blocks(.true.,options,snapshots%iteration,assess=.true.)
                csf_count = total_csf_count
            end if
            call report_fields(mpi_rank,snapshots%reverse,calculate_lagrange_multipliers, &
                build_orbital_potential,snapshots%assess)
            call release_contractions("assessment")
            if (mpi_rank==0) close(summary_output_unit)
            call release_scf_workspace(extended_optimal_level)
            call mixing%release()
            if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
            call occupation_storage%release()
            return
        end if
        if (extended_optimal_level) then
            call_started = solver_now()
            call solve_hamiltonian_blocks (first_davidson_solve,options,0)
            call mixing%touch()
            if (solver_profile_enabled()) call record_solver_stage("solve_hamiltonian_blocks", 0, 0, 0, &
                solver_now()-call_started, source="initial")
            call_started = solver_now()
            call update_scf_mixing (weighted_average_energy)
            if (solver_profile_enabled()) call record_solver_stage("update_scf_mixing", 0, 0, 0, &
                solver_now()-call_started, source="initial")
            energy_status = scf_energy_test(0, weighted_average_energy, previous_weighted_average_energy, working_tolerance)
            if (energy_status < 0) then
                call report_failure("Invalid energy")
                error stop "SCF stop reason=invalid-energy"
            end if
            if (mpi_rank==0.and..not.frozen) call control%monitor_cycle(0,weighted_average_energy)
            if (detailed_scf .and. mpi_rank==0) call trace%levels(weighted_average_energy)
        else
            call begin_density_epoch()
        end if
        first_davidson_solve = .false.
        do scf_iteration = 1, maximum_scf_iterations
            iteration_started = solver_now()
            trace%iteration = scf_iteration
            trace%update = 0
            call check_occupations(issue)
            if (issue%stage/="") then
                if (mpi_rank==0) call report_radial_issue(issue,scf_iteration,0)
                if (mpi_rank==0) call report_failure("Invalid varied orbital occupation")
                error stop "Invalid varied orbital occupation"
            end if
            if (detailed_scf .and. mpi_rank==0) call trace%start(scf_iteration)
            if (mpi_rank == 0) call write_iteration_heading(scf_iteration)

            ! Update the Lagrange multipliers using the current orbital occupations.

            call_started = solver_now()
            call calculate_lagrange_multipliers (extended_optimal_level)
            if (solver_profile_enabled()) call record_solver_stage("lagrange_multipliers", 0, 0, 0, &
                solver_now()-call_started, source="iteration")

            if (mpi_rank==0.and.scf_iteration==1) call snapshots%publish(0)

            ! Improve all orbitals in turn

            maximum_orbital_damping = 0.0_real64
            if (mpi_rank == 0.and..not.frozen) call write_orbital_heading()
            do orbital_index = 1, orbital_count
                orbital_update_index = orbital_update_order(orbital_index)
                if (is_orbital_fixed(orbital_update_index)) cycle
                call_started = solver_now()
                call improve_orbital (extended_optimal_level, orbital_update_index, sort_by_self_consistency, &
                    & maximum_orbital_damping,trace,control)
                if (solver_profile_enabled()) call record_solver_stage("orbital_update", 0, orbital_update_index, 0, &
                    solver_now()-call_started, source="iteration")
            end do
            ! An improvement may reduce the next sweep's budget. Keep this sweep's bound fixed.
            if (detailed_scf .and. mpi_rank==0) trace%extra = .true.
            extra_updates = max(0,orbital_updates_per_scf_iteration)
            do extra_orbital_update = 0, extra_updates
                call find_least_consistent_orbital(least_consistent_orbital)
                if (least_consistent_orbital > 0) then
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) &
                        least_consistent_orbital = 0
                end if
                if (least_consistent_orbital < 0) then
                    call report_failure("Invalid orbital")
                    error stop "SCF stop reason=invalid-orbital"
                end if
                orbital_passed = least_consistent_orbital == 0
                if (orbital_passed .or. extra_orbital_update == extra_updates) exit
                call_started = solver_now()
                call improve_orbital (extended_optimal_level, least_consistent_orbital, sort_by_self_consistency, &
                    & maximum_orbital_damping,trace,control)
                if (solver_profile_enabled()) call record_solver_stage("extra_orbital_update", 0, &
                    least_consistent_orbital, 0, solver_now()-call_started, source="iteration")
            end do
            if (rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)

            ! Orthogonalize after the orbital sweep when per-orbital orthogonality enforcement is disabled.
            if (.not.enforce_orbital_orthogonality) then
                call_started = solver_now()
                call orthogonalize_radial_orbitals
                if (solver_profile_enabled()) call record_solver_stage("orthogonalize_radials", 0, 0, 0, &
                    solver_now()-call_started, source="iteration")
            end if

            ! Write this iteration's radial wavefunctions to the selected output path.

            if (mpi_rank == 0) then
                call_started = solver_now()
                call write_scf_radial_wavefunctions (output_wavefunction_path)
                if (solver_profile_enabled()) call record_solver_stage("write_wavefunctions", 0, 0, 0, &
                    solver_now()-call_started, source="iteration")
            end if

            if (extended_optimal_level) then
                call_started = solver_now()
                call release_contractions("solve")
                call solve_hamiltonian_blocks(first_davidson_solve,options,scf_iteration)
                if (solver_profile_enabled()) call record_solver_stage("solve_hamiltonian_blocks", 0, 0, 0, &
                    solver_now()-call_started, source="iteration")
                call_started = solver_now()
                call update_scf_mixing (weighted_average_energy)
                if (solver_profile_enabled()) call record_solver_stage("update_scf_mixing", 0, 0, 0, &
                    solver_now()-call_started, source="iteration")
                energy_status = scf_energy_test(scf_iteration, weighted_average_energy, &
                    previous_weighted_average_energy, working_tolerance)
                if (energy_status < 0) then
                    call report_failure("Invalid energy")
                    error stop "SCF stop reason=invalid-energy"
                end if
                if (detailed_scf .and. mpi_rank==0) call trace%levels(weighted_average_energy)
                if (mpi_rank==0) call snapshots%publish(scf_iteration)
                if (scf_iteration>1) energy_change = weighted_average_energy-previous_weighted_average_energy
                previous_weighted_average_energy = weighted_average_energy
            end if
            call decide_scf_action(stopping_mode,frozen,orbital_passed,energy_status,scf_iteration, &
                maximum_scf_iterations,streak,action)
            if (action < 0) then
                call report_failure("Invalid decision")
                error stop "SCF stop reason=invalid-decision"
            end if
            if (detailed_scf .and. mpi_rank==0) call trace%finish(orbital_passed,energy_status,streak,action)
            if (action==scf_continue .and. damping_policy=="adaptive") then
                if (mpi_rank==0) call control%finish_sweep(scf_iteration,working_tolerance)
            end if
            if (mpi_rank==0.and.extended_optimal_level.and..not.frozen) &
                call control%monitor_cycle(scf_iteration,weighted_average_energy)
            if (solver_profile_enabled()) call record_solver_stage("scf_iteration", 0, 0, 0, &
                solver_now()-iteration_started, source="iteration")
            if (action==scf_continue) cycle
            if (mpi_rank==0) call report_result(action,scf_iteration,orbital_passed,energy_status,energy_change)
            if (snapshots%capture/="") then
                call report_fields(mpi_rank,.false.,calculate_lagrange_multipliers, &
                    build_orbital_potential)
            end if
            if (action/=scf_converged) exit
            if (rmcdhf_debug_flags(25) .and. .not.rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)
            exit

        end do


        call release_contractions("scf_end")
        if (mpi_rank == 0) then
            call close_mixing_stream(mixing_output_unit)
            call finish_summary
        end if
        ! Deallocate storage
        call release_scf_workspace(extended_optimal_level)
        call mixing%release()
        if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
        call occupation_storage%release()

        return
    end subroutine run_scf_iterations
end module run_scf_iterations_interface
