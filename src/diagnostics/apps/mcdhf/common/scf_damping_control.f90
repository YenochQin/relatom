module scf_damping_control
    use iso_fortran_env, only: real64, output_unit
    use scf_damping_rules, only: damping_state, weight_decision, norm_limit
    use scf_cycle_detection, only: cycle_history
    use scf_iteration_state, only: orbital_self_consistency_errors
    use atomic_calculation_state, only: working_tolerance
    use scf_report, only: orbital_label
    implicit none (type, external)
    private
    public :: weight_decision

    type, public :: norm_history
        integer :: large = 0, rising = 0
        real(real64) :: previous = 0
    contains
        procedure :: observe
    end type

    type, public, extends(damping_state) :: damping_control
        logical :: exclude_cycle = .false.
        type(cycle_history), private :: cycles
    contains
        procedure :: choose_weight
        procedure :: finish_sweep
        procedure :: monitor_cycle
    end type
contains
    pure subroutine observe(self,norm)
        class(norm_history), intent(inout) :: self
        real(real64), intent(in) :: norm

        self%large = merge(self%large+1,0,norm >= norm_limit)
        self%rising = merge(self%rising+1,0,self%large > 1 .and. norm > self%previous)
        self%previous = norm
    end subroutine

    subroutine choose_weight(self,orbital,norm,old_energy,weight,evaluated)
        class(damping_control), intent(inout) :: self
        integer, intent(in) :: orbital
        real(real64), intent(in) :: norm, old_energy
        real(real64), intent(out) :: weight
        logical, intent(out) :: evaluated
        type(weight_decision) :: choice
        choice = self%decide_weight(orbital,norm,old_energy)
        weight = choice%weight
        evaluated = choice%evaluated
    end subroutine

    subroutine finish_sweep(self,iteration,tolerance)
        class(damping_control), intent(inout) :: self
        integer, intent(in) :: iteration
        real(real64), intent(in) :: tolerance
        if (self%recovery_needed(iteration,tolerance)) self%exclude_cycle=.true.
        call self%damping_state%finish_sweep(iteration,tolerance)
    end subroutine

    subroutine monitor_cycle(self,iteration,energy)
        use orbital_csf_basis, only: orbital_count
        use fixed_orbital_flags, only: is_orbital_fixed
        class(damping_control), intent(inout) :: self
        integer, intent(in) :: iteration
        real(real64), intent(in) :: energy
        integer :: i,period
        logical :: matched(orbital_count)
        real(real64) :: errors(orbital_count)

        errors = 0
        if (iteration>0) then
            where (.not.is_orbital_fixed(:orbital_count)) errors = orbital_self_consistency_errors(:orbital_count)
        end if
        call self%cycles%observe(iteration,energy,working_tolerance,errors,self%exclude_cycle,period,matched)
        self%exclude_cycle = .false.
        if (period==0) return
        do i=1,orbital_count
            if (matched(i)) write(output_unit,'(3(a,i0),2a)') "SCF cycle_candidate iter=",iteration, &
                " period=",period," index=",i," orbital=",trim(orbital_label(i))
        end do
    end subroutine
end module scf_damping_control
