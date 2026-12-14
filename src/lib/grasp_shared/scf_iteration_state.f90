module scf_iteration_state
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,    only: max_orbitals
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! The initial Hamiltonian solve and Davidson basis selection are independent.
    logical :: first_hamiltonian_solve = .true., first_multiplier_call = .true.
    integer :: previous_damped_orbital = 0
    real(real64) :: previous_damping_change = 0.0_real64

    ! Module state
    real(real64) :: orbital_occupation_weights(max_orbitals)
    integer :: radial_solution_methods(max_orbitals)
    real(real64) :: orbital_self_consistency_errors(max_orbitals)
    real(real64) :: lower_trial_energy_bound, upper_trial_energy_bound, initial_lower_trial_energy_bound, &
        initial_upper_trial_energy_bound, asymptotic_nuclear_charge
    integer :: direct_coefficient_count, exchange_coefficient_count, y_potential_coefficient_count, &
        direct_coefficient_capacity, exchange_coefficient_capacity, y_potential_coefficient_capacity
    real(real64), allocatable :: direct_coefficients(:), exchange_coefficients(:), y_potential_coefficients(:)
    integer, allocatable :: direct_orbital_indices(:), exchange_coefficient_labels(:), y_potential_coefficient_labels(:)
contains
    subroutine reset_scf_history()
        first_hamiltonian_solve = .true.
        first_multiplier_call = .true.
        previous_damped_orbital = 0
        previous_damping_change = 0.0_real64
    end subroutine

    subroutine reserve_potential_coefficients(labels, coefficients, capacity, required)
        integer, allocatable, intent(inout) :: labels(:)
        real(real64), allocatable, intent(inout) :: coefficients(:)
        integer, intent(inout) :: capacity
        integer, intent(in) :: required
        integer :: new_capacity
        integer, allocatable :: new_labels(:)
        real(real64), allocatable :: new_coefficients(:)

        if (required <= capacity) return
        if (capacity > huge(capacity)-capacity) error stop "SCF coefficient capacity overflow"
        new_capacity = max(64, 2*capacity, required)
        allocate(new_labels(new_capacity), new_coefficients(new_capacity))
        ! A request comes when the next coefficient would exceed the current table.
        if (capacity > 0) then
            new_labels(:capacity) = labels(:capacity)
            new_coefficients(:capacity) = coefficients(:capacity)
        end if
        call move_alloc(new_labels, labels)
        call move_alloc(new_coefficients, coefficients)
        capacity = new_capacity
    end subroutine reserve_potential_coefficients
end module scf_iteration_state
