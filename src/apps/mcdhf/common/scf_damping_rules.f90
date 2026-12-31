! Monitor complete sweeps, including extra improvements. A transition applies only to the next sweep.
module scf_damping_rules
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    use correlation_orbital_flags, only: is_correlation_orbital
    use orbital_csf_basis, only: previous_orbital_energy_changes
    use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
    use scf_damping_factors, only: orbital_damping_factors
    use scf_policy, only: damping_policy, fixed_weight, update_damping
    use atomic_calculation_state, only: working_tolerance
    use scf_report, only: orbital_label
    implicit none (type, external)
    private

    integer, parameter :: window = 5, minimum_hold = 20
    integer, parameter :: normal = 0, recovery = 1, strong = 2
    real(real64), parameter :: weights(recovery:strong) = [0.50_real64, 0.75_real64]
    real(real64), parameter :: rebound_limit = 64.0_real64, norm_limit = 10.0_real64

    type, public :: weight_decision
        real(real64) :: weight
        logical :: evaluated
    end type
    public :: norm_limit
    type, public :: damping_state
        ! Only mode needs broadcasting. Rank zero owns the detector history.
        integer :: mode = normal
        integer, private :: count = 0, dominant = 0, last_transition = 0
        real(real64), private :: errors(window) = 0, peak = 0, raw_norm = 0
    contains
        procedure :: decide_weight
        procedure :: recovery_needed
        procedure :: finish_sweep
    end type
contains

    function decide_weight(self, orbital, norm, old_energy) result(choice)
        class(damping_state), intent(inout) :: self
        integer, intent(in) :: orbital
        real(real64), intent(in) :: norm, old_energy
        type(weight_decision) :: choice
        logical :: eligible
        real(real64) :: error

        error = orbital_self_consistency_errors(orbital)
        choice%evaluated = fixed_weight >= 0 .or. error > working_tolerance
        associate(factor => orbital_damping_factors(orbital))
            if (damping_policy == "adaptive") then
                eligible = radial_solution_methods(orbital) == 3 .and. is_correlation_orbital(orbital)
                ! Negative factors explicitly pin the old weight, even below tolerance.
                if (factor < 0) then
                    choice%weight = abs(factor)
                    choice%evaluated = .true.
                    return
                end if
                if (eligible) then
                    if (self%dominant == 0 .or. error > self%peak) then
                        self%dominant = orbital
                        self%peak = error
                        self%raw_norm = norm
                    end if
                    if (self%mode /= normal) then
                        previous_orbital_energy_changes(orbital) = 0.0_real64
                        factor = weights(self%mode)
                        choice%weight = factor
                        choice%evaluated = .true.
                        return
                    end if
                end if
            end if
            choice%weight = 0.0_real64
            if (choice%evaluated) then
                call update_damping(orbital,old_energy,factor)
                choice%weight = abs(factor)
            end if
        end associate
    end function

    logical function recovery_needed(self,iteration,tolerance)
        class(damping_state), intent(in) :: self
        integer, intent(in) :: iteration
        real(real64), intent(in) :: tolerance
        real(real64) :: reference
        reference = max(tolerance,minval(self%errors))
        recovery_needed = self%dominant/=0 .and. self%count==window .and. self%raw_norm>=norm_limit .and. &
            self%peak/rebound_limit>=reference
        if (self%mode==recovery .and. iteration-self%last_transition<minimum_hold) recovery_needed=.false.
    end function

    subroutine finish_sweep(self, iteration, tolerance)
        class(damping_state), intent(inout) :: self
        integer, intent(in) :: iteration
        real(real64), intent(in) :: tolerance
        real(real64) :: reference

        if (self%dominant == 0) return
        if (self%recovery_needed(iteration,tolerance)) then
            reference = max(tolerance,minval(self%errors))
            write(output_unit,'(a,i0,2a,3(a,es16.8e3))') "SCF rebound iter=",iteration, &
                " orbital=",trim(orbital_label(self%dominant)), " error=",self%peak, &
                " reference=",reference," norm=",self%raw_norm
            if (self%mode < strong) then
                self%mode = self%mode+1
                self%last_transition = iteration
                self%count = 0
                write(output_unit,'(a,i0,a,i0,a,f4.2)') "SCF recovery level=",self%mode, &
                    " effective_iter=",iteration+1," weight=",weights(self%mode)
            else
                write(output_unit,'(a)') "SCF rebound persists at weight=0.75"
            end if
        else
            self%errors(1:window-1) = self%errors(2:window)
            self%errors(window) = self%peak
            self%count = min(window,self%count+1)
        end if
        self%dominant = 0
        self%peak = 0
        self%raw_norm = 0
    end subroutine

end module scf_damping_rules
