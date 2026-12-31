! One SCF decision uses one complete sweep, including its extra updates.
module scf_sweeps
    use iso_fortran_env, only: real64,int64
    use input_error_handling, only: abort_input,fail_input_io
    use scf_iteration_state, only: reset_scf_history, maximum_scf_iterations,orbital_self_consistency_errors, &
        direct_coefficient_capacity,exchange_coefficient_capacity,y_potential_coefficient_capacity,direct_coefficients, &
        exchange_coefficients,y_potential_coefficients,direct_orbital_indices,exchange_coefficient_labels, &
        y_potential_coefficient_labels
    use scf_orbital_order, only: orbital_update_order
    use scf_policy, only: stopping_mode,correlation_phase
    use scf_orthogonality_control, only: enforce_orbital_orthogonality
    use scf_damping_control, only: damping_control
    use scf_stopping, only: decide_scf_action,scf_limit,scf_energy_test,energy_disabled
    use fixed_orbital_flags, only: is_orbital_fixed
    use orbital_csf_basis, only: orbital_count,csf_count
    use atomic_calculation_state, only: working_tolerance,selected_level_count
    use solver_dimensions, only: block_offsets
    use symmetry_block_offsets, only: total_csf_count,mixing_coefficient_storage_size,csf_offsets_by_block, &
        eigenvalue_offsets_by_block,mixing_offsets_by_block
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block,eigenvector_counts_by_block,symmetry_block_count
    use eigenstate_expansions, only: shifted_eigenvalues,csf_mixing_coefficients
    use level_symmetry_metadata, only: level_parity_signs,level_two_j_plus_one
    use block_mean_energies, only: mean_energy_by_block
    use find_least_consistent_orbital_interface, only: find_least_consistent_orbital
    implicit none (type,external)
    private
    public :: initialize_sweeps, allocate_mixing, initialize_potentials, mixing_bytes, next_extra

    type, public :: scf_sweep
        logical :: frozen,orbital_passed=.false.
        integer :: iteration=0,energy_status=energy_disabled,streak=0,action=scf_limit
        integer, allocatable :: varied(:)
        real(real64) :: energy,previous=0,change=0
        type(damping_control) :: control
    contains
        procedure :: evaluate_energy, decide
    end type
contains
    subroutine initialize_sweeps(state,eol,abort_handler)
        type(scf_sweep), intent(out) :: state
        logical, intent(in) :: eol
        procedure(abort_input), optional :: abort_handler
        integer :: n,status,invalid_block

        call reset_scf_history()
        if (correlation_phase=="overlap".and.(.not.eol.or..not.enforce_orbital_orthogonality)) &
            call fail_input_io(0,-1,"Overlap phase requires EOL with per-update orthogonalization",abort_handler)
        state%frozen=all(is_orbital_fixed(:orbital_count))
        state%varied=pack(orbital_update_order(:orbital_count),.not.is_orbital_fixed(orbital_update_order(:orbital_count)))
        total_csf_count=csf_count
        n=symmetry_block_count
        allocate(csf_offsets_by_block(n),eigenvalue_offsets_by_block(n),mixing_offsets_by_block(n), &
            mean_energy_by_block(n),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF block storage",abort_handler)
        call block_offsets(csf_counts_by_block(1:n),eigenvector_counts_by_block,mixing_coefficient_storage_size, &
            invalid_block,csf_offsets_by_block,eigenvalue_offsets_by_block,mixing_offsets_by_block)
        if (invalid_block<0) call fail_input_io(0,-1,"MCDHF block count mismatch for mixing offsets",abort_handler)
        if (invalid_block>0) call fail_input_io(0,-1,"Invalid MCDHF mixing offsets",abort_handler)
    end subroutine

    integer(int64) function mixing_bytes()
        mixing_bytes=8_int64*mixing_coefficient_storage_size+8_int64*selected_level_count
    end function

    subroutine allocate_mixing(distributed,abort_handler)
        logical, intent(in) :: distributed
        procedure(abort_input), optional :: abort_handler
        integer :: status
        allocate(shifted_eigenvalues(selected_level_count),csf_mixing_coefficients(mixing_coefficient_storage_size),stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF mixing storage",abort_handler)
        if (distributed) then
            allocate(level_two_j_plus_one(selected_level_count),level_parity_signs(selected_level_count),stat=status)
            if (status/=0) call fail_input_io(status,-1,"MCDHF level metadata",abort_handler)
        end if
    end subroutine

    subroutine initialize_potentials(capacity,abort_handler)
        integer, intent(in) :: capacity
        procedure(abort_input), optional :: abort_handler
        integer :: status
        direct_coefficient_capacity=capacity
        exchange_coefficient_capacity=capacity
        y_potential_coefficient_capacity=capacity
        if (capacity==0) return
        allocate(direct_orbital_indices(capacity),direct_coefficients(capacity),exchange_coefficient_labels(capacity), &
            exchange_coefficients(capacity),y_potential_coefficient_labels(capacity),y_potential_coefficients(capacity), &
            stat=status)
        if (status/=0) call fail_input_io(status,-1,"MCDHF potential storage",abort_handler)
    end subroutine

    integer function next_extra() result(orbital)
        call find_least_consistent_orbital(orbital)
        if (orbital>0) then
            if (orbital_self_consistency_errors(orbital)<=working_tolerance) orbital=0
        end if
    end function

    subroutine evaluate_energy(self)
        class(scf_sweep), intent(inout) :: self
        self%energy_status=scf_energy_test(self%iteration,self%energy,self%previous,working_tolerance)
        if (self%iteration>1) self%change=self%energy-self%previous
        if (self%iteration>0) self%previous=self%energy
    end subroutine

    subroutine decide(self)
        class(scf_sweep), intent(inout) :: self
        call decide_scf_action(stopping_mode,self%frozen,self%orbital_passed,self%energy_status, &
            self%iteration,maximum_scf_iterations,self%streak,self%action)
    end subroutine
end module scf_sweeps
