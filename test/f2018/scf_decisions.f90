! Exercise the numerical boundaries independently of the orbital solver.
program scf_decisions
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use, intrinsic :: ieee_exceptions, only: ieee_get_flag, ieee_invalid, ieee_divide_by_zero, ieee_overflow
    use scf_stopping, only: scf_energy_test, scf_stop_reason, energy_first, energy_passed, energy_failed, &
        energy_zero, energy_invalid
    use scf_stopping, only: decide_scf_action, scf_continue, scf_converged, scf_fixed, scf_limit, scf_invalid
    use scf_diagnostics, only: spinor_change
    use scf_policy, only: detailed_scf, stopping_mode, correlation_phase, policy_defaults, resolve_default_phase
    use scf_iteration_state, only: orbital_self_consistency_errors
    use radial_trial_control, only: record_radial_risk
    use solve_radial_orbital_interface, only: normalization_step
    use scf_iteration_state, only: radial_history
    use orbital_csf_basis, only: orbital_count, orbital_energy_parameters
    use scf_policy, only: configure_scf_policy, initial_extra_updates, update_damping, difference_weight
    use scf_iteration_state, only: reset_scf_history
    use fixed_orbital_flags, only: is_orbital_fixed
    use find_least_consistent_orbital_interface, only: find_least_consistent_orbital
    implicit none (type, external)
    real(real64), parameter :: one = 1.0_real64, zero = 0.0_real64, tolerance = 1.e-8_real64
    real(real64) :: nan, infinity
    integer :: worst, invalid
    real(real64) :: factor
    character(32) :: settings(size(policy_defaults))
    logical :: raised, found
    real(real64) :: step

    nan = ieee_value(one,ieee_quiet_nan)
    infinity = ieee_value(one,ieee_positive_inf)
    if (scf_energy_test(1,one,one,tolerance) /= energy_first) error stop "initial energy"
    if (scf_energy_test(2,one,one,tolerance) /= energy_passed) error stop "stationary"
    if (scf_energy_test(2,one,0.5_real64,500.0_real64) /= energy_failed) error stop "strict comparison"
    if (scf_energy_test(2,zero,zero,tolerance) /= energy_zero) error stop "zero"
    if (scf_energy_test(2,tiny(one),tiny(one),tolerance) /= energy_passed) error stop "small energy"
    if (scf_energy_test(2,tiny(one),huge(one),tolerance) /= energy_failed) error stop "large ratio"
    if (scf_energy_test(2,huge(one),-huge(one),tolerance) /= energy_failed) error stop "opposite signs"
    if (scf_energy_test(2,nan,one,tolerance) /= energy_invalid) error stop "NaN"
    if (scf_energy_test(2,one,infinity,tolerance) /= energy_invalid) error stop "infinite history"
    if (scf_energy_test(2,one,one,nan) /= energy_invalid) error stop "invalid tolerance"
    if (scf_stop_reason(.false.,.true.,energy_invalid) /= "invalid") error stop "masked failure"
    if (scf_stop_reason(.false.,.true.,energy_passed) /= "both") error stop "both"
    if (scf_stop_reason(.false.,.true.,energy_zero) /= "orbital") error stop "orbital"
    if (scf_stop_reason(.false.,.false.,energy_zero) /= "limit") error stop "limit"

    block
        integer :: streak, action, phase
        real(real64) :: x(3,2), y(3,2), distance, peak
        real(real64), parameter :: grid(*) = [0.0_real64,1.0_real64,3.0_real64]

        streak = 0
        call decide_scf_action("legacy",.false.,.false.,energy_passed,2,2,streak,action)
        if (action/=scf_converged) error stop "legacy energy path"
        call decide_scf_action("legacy",.false.,.true.,energy_failed,2,2,streak,action)
        if (action/=scf_converged) error stop "legacy orbital path"
        call decide_scf_action("joint",.false.,.true.,energy_first,1,2,streak,action)
        if (action/=scf_continue) error stop "joint first sweep"
        call decide_scf_action("joint",.false.,.false.,energy_passed,2,2,streak,action)
        if (action/=scf_limit) error stop "joint energy only"
        call decide_scf_action("joint",.false.,.true.,energy_zero,2,2,streak,action)
        if (action/=scf_limit) error stop "joint zero denominator"
        call decide_scf_action("joint",.false.,.true.,energy_passed,2,2,streak,action)
        if (action/=scf_converged) error stop "joint on last sweep"
        streak = 0
        call decide_scf_action("joint2",.false.,.true.,energy_passed,2,5,streak,action)
        if (action/=scf_continue .or. streak/=1) error stop "premature joint2"
        call decide_scf_action("joint2",.false.,.true.,energy_failed,3,5,streak,action)
        if (action/=scf_continue .or. streak/=0) error stop "joint2 streak not reset"
        call decide_scf_action("joint2",.false.,.true.,energy_passed,4,5,streak,action)
        if (action/=scf_continue .or. streak/=1) error stop "nonadjacent joint2"
        call decide_scf_action("joint2",.false.,.true.,energy_passed,5,5,streak,action)
        if (action/=scf_converged .or. streak/=2) error stop "joint2 on last sweep"
        call decide_scf_action("fixed",.false.,.true.,energy_passed,2,3,streak,action)
        if (action/=scf_continue) error stop "early fixed exit"
        call decide_scf_action("fixed",.false.,.true.,energy_passed,3,3,streak,action)
        if (action/=scf_fixed) error stop "fixed status"
        call decide_scf_action("fixed",.true.,.true.,energy_invalid,1,1,streak,action)
        if (action/=scf_invalid) error stop "masked invalid data"
        call decide_scf_action("joint2",.true.,.true.,energy_first,1,1,streak,action)
        if (action/=scf_converged) error stop "frozen exemption"
        x = 0
        x(2,1) = 1
        y = -x
        y(3,2) = 2
        call spinor_change(grid,x,y,distance,peak,phase)
        if (phase/=-1 .or. abs(distance-2)>epsilon(one) .or. abs(peak-2)>epsilon(one)) error stop "spinor tail"
    end block

    ! Cd I AS1, sweep 100 (evidence 0058). Only the maximum was printed at full precision.
    block
        real(real64), parameter :: cd_tolerance = 1.5625000000000006e-8_real64
        integer :: streak, action

        orbital_count = 22
        is_orbital_fixed(:22) = .true.
        is_orbital_fixed([15,16,18,19,20,21,22]) = .false.
        orbital_self_consistency_errors(:22) = zero
        ! File order: 4f-, 4f, 5s (fixed), 5p-, 5p, 5d-, 5d, 6s.
        orbital_self_consistency_errors(15:22) = [1.80e-10_real64,4.90e-12_real64,zero, &
            4.1934895955442035e-8_real64,3.36e-9_real64,1.61e-8_real64,3.16e-9_real64,1.46e-8_real64]
        call find_least_consistent_orbital(worst)
        if (worst /= 18) error stop "Cd AS1 expected 5p-"
        streak = 0
        call decide_scf_action("joint2",.false.,orbital_self_consistency_errors(worst)<=cd_tolerance, &
            energy_passed,100,100,streak,action)
        if (action /= scf_limit .or. streak /= 0) error stop "Cd AS1 energy alone cannot pass joint2"
        ! Counterfactual: correcting 5p- alone leaves 5d- above tolerance.
        orbital_self_consistency_errors(18) = zero
        call find_least_consistent_orbital(worst)
        if (worst /= 20) error stop "Cd AS1 expected 5d-"
        if (orbital_self_consistency_errors(worst) <= cd_tolerance) error stop "Cd AS1 missed second blocker"
        if (orbital_self_consistency_errors(22) > cd_tolerance) error stop "Cd AS1 6s below tolerance"
    end block

    orbital_count = 3
    is_orbital_fixed(:3) = [.true.,.false.,.false.]
    orbital_self_consistency_errors(:3) = [nan,one,zero]
    call find_least_consistent_orbital(worst)
    if (worst /= 2) error stop "frozen orbital"
    orbital_self_consistency_errors(2) = nan
    call find_least_consistent_orbital(worst)
    if (worst /= -2) error stop "NaN hidden by next orbital"
    orbital_self_consistency_errors(2) = infinity
    call find_least_consistent_orbital(worst)
    if (worst /= -2) error stop "infinite error"

    settings = ""
    call configure_scf_policy(settings,invalid)
    if (correlation_phase/="overlap") error stop "default EOL phase"
    call resolve_default_phase(settings(6),.false.,.true.)
    if (correlation_phase/="origin") error stop "non-EOL phase"
    call resolve_default_phase(settings(6),.true.,.false.)
    if (correlation_phase/="origin") error stop "sweep orthogonalization phase"
    call resolve_default_phase(settings(6),.true.,.true.)
    if (correlation_phase/="overlap") error stop "per-update default phase"
    if (detailed_scf .or. stopping_mode/="joint") error stop "expected joint by default"
    if (invalid /= 0 .or. initial_extra_updates(4,.false.) /= 1) error stop "default updates"
    if (initial_extra_updates(4,.true.) /= 0) error stop "correlation orbitals"
    if (abs(difference_weight(one,one)) > zero) error stop "equal occupations"
    if (abs(difference_weight(one,0.85_real64)-0.5_real64) > 1.e-14_real64) error stop "smooth midpoint"
    if (difference_weight(one,0.89_real64) >= difference_weight(one,0.81_real64)) error stop "smooth transition"
    call reset_scf_history()
    factor = zero
    orbital_energy_parameters(1) = 0.8_real64
    call update_damping(1,one,factor)
    orbital_energy_parameters(1) = one
    call update_damping(1,0.8_real64,factor)
    if (abs(factor-0.1_real64) > epsilon(one)) error stop "relative history"

    settings = [character(32) :: "sum","consecutive","extended","guarded","joint2","overlap"]
    call configure_scf_policy(settings,invalid)
    if (invalid /= 0 .or. initial_extra_updates(4,.false.) /= 5) error stop "extended updates"
    call resolve_default_phase(settings(6),.false.,.true.)
    if (correlation_phase/="overlap") error stop "phase setting"
    if (difference_weight(one,0.5_real64) > zero) error stop "sum"
    factor = zero
    call update_damping(1,0.8_real64,factor)
    orbital_energy_parameters(1) = 0.8_real64
    call update_damping(1,one,factor)
    if (.not.detailed_scf .or. stopping_mode/="joint2") error stop "joint2 policy"
    if (abs(factor-0.25_real64) > epsilon(one)) error stop "consecutive history"
    settings = [character(32) :: "hybrid","fixed=0.125","2","standard","","origin"]
    call configure_scf_policy(settings,invalid)
    call resolve_default_phase(settings(6),.true.,.true.)
    if (correlation_phase/="origin") error stop "explicit origin"
    if (detailed_scf .or. stopping_mode/="joint") error stop "stale stopping policy"
    if (invalid /= 0 .or. initial_extra_updates(4,.true.) /= 2) error stop "explicit updates"
    if (difference_weight(one,0.85_real64) < one) error stop "hybrid"
    call update_damping(1,one,factor)
    if (abs(factor-0.125_real64) > epsilon(one)) error stop "fixed weight"
    settings = [character(32) :: "bad","fixed=1","-1","unsupported","bad","bad"]
    do worst=1,size(settings)
        call configure_scf_policy(settings,invalid)
        if (invalid /= worst) error stop "invalid policy accepted"
        settings(worst) = ""
    end do
    call normalization_step([one],[one],one,zero,one,.true.,step,found)
    if (found) error stop "negative discriminant accepted for method 4"
    call normalization_step([one],[one],one,zero,one,.false.,step,found)
    if (.not.found .or. abs(step)>zero) error stop "method 2 vertex"
    call normalization_step([one],[one],zero,zero,-one,.true.,step,found)
    if (found) error stop "zero variation"
    call normalization_step([one],[one],one,2*one,one,.true.,step,found)
    if (.not.found .or. abs(step+one)>epsilon(one)) error stop "double root"
    call normalization_step([one],[one],huge(one),zero,-huge(one),.true.,step,found)
    if (.not.found .or. abs(step-one)>epsilon(one)) error stop "scaled quadratic"
    call normalization_step([one],[one],one,nan,one,.true.,step,found)
    if (found) error stop "invalid coefficient"
    call normalization_step([one],[infinity],one,zero,-one,.true.,step,found)
    if (found) error stop "invalid variation"
    call reset_scf_history()
    do worst=1,5
        call record_radial_risk(radial_history(1),0.2_real64,real(worst,real64),found)
        if (found .neqv. (worst==5)) error stop "radial risk persistence"
    end do
    call record_radial_risk(radial_history(2),0.1_real64,one,found)
    if (found) error stop "orbital history leaked"
    radial_history(1)%prefer_variation = .true.
    call reset_scf_history()
    call record_radial_risk(radial_history(1),0.1_real64,one,found)
    if (found .or. radial_history(1)%growth_count/=0) error stop "radial retry survived reset"
    call test_cycles()
    call test_norm_history()
    call test_adaptive()
    call test_dialogue(["y"],"","adaptive")
    call test_dialogue([character(8) :: "p","","","","","y"],"","adaptive")
    call test_dialogue([character(8) :: "p","","relative","","","y"],"","relative")
    call test_dialogue([character(8) :: "f","origin","p","","relative","","","y"],"origin","relative")
    call test_dialogue([character(8) :: "f","","y"],"overlap","adaptive")
    call test_dialogue([character(8) :: "s","joint","p","","adaptive","","","y"],"","adaptive")
    call test_dialogue([character(8) :: "s","joint","f","origin","p","","adaptive","","","y"],"origin","adaptive")
    call test_dialogue([character(8) :: "f","overlap","y"],"overlap","adaptive")
    call ieee_get_flag(ieee_invalid,raised)
    if (raised) error stop "invalid arithmetic"
    call ieee_get_flag(ieee_divide_by_zero,raised)
    if (raised) error stop "divided by zero"
    call ieee_get_flag(ieee_overflow,raised)
    if (raised) error stop "overflow"
contains
    ! Round-trip the real prompt and log formats without starting a solver.
    subroutine test_dialogue(answers,requested,damping)
        use iso_fortran_env, only: input_unit
        use scf_policy, only: choice_length, read_scf_settings, record_scf_settings, damping_policy
        character(*), intent(in) :: answers(:),requested,damping
        character(choice_length) :: original(size(policy_defaults)),replayed(size(policy_defaults))
        logical :: defaults
        integer :: i

        close(input_unit)
        open(input_unit,status="scratch",form="formatted",action="readwrite")
        do i=1,size(answers)
            write(input_unit,'(a)') trim(answers(i))
        end do
        rewind(input_unit)
        call read_scf_settings(defaults,original)
        if (.not.defaults.or.original(6)/=requested.or.damping_policy/=damping) error stop "phase input"
        rewind(input_unit)
        call record_scf_settings(input_unit,defaults,original)
        rewind(input_unit)
        call read_scf_settings(defaults,replayed)
        close(input_unit)
        if (.not.defaults.or.any(original/=replayed)) error stop "phase log replay"
        call resolve_default_phase(replayed(6),.true.,.true.)
        if (requested=="origin") then
            if (correlation_phase/="origin") error stop "lost origin override"
        else
            if (correlation_phase/="overlap") error stop "lost overlap default"
        end if
    end subroutine

    subroutine test_cycles()
        use scf_cycle_detection, only: cycle_history
        type(cycle_history) :: history, skipped, flat, decaying, noise, gap, late, extreme
        integer :: p,i,period
        real(real64) :: energy,errors(2),amplitude
        logical :: matched(2)

        do p=2,32
            history = cycle_history()
            do i=0,3*p+1
                energy = -100.0_real64+mod(i,p)
                errors = [one,real(mod(i,p),real64)]
                call history%observe(i,energy,tolerance,errors,.false.,period,matched)
                if (i==3*p) then
                    if (period/=p .or. matched(1) .or. .not.matched(2)) error stop "cycle or orbital"
                else if (period/=0) then
                    error stop "early or duplicate cycle"
                end if
            end do
        end do
        do i=0,110
            energy = -100.0_real64+mod(i,2)
            amplitude = real(mod(i,2),real64)
            errors = [one,amplitude]
            ! More than 96 samples. A flat energy history cannot trigger on errors alone.
            call late%observe(i,merge(energy,-100.0_real64,i>96),tolerance,errors,.false.,period,matched)
            if (period/=merge(2,0,i==102)) error stop "cycle after history rollover"
            call extreme%observe(i,merge(huge(one),-huge(one),amplitude>0),tolerance,errors,.false.,period,matched)
            if (period/=0) error stop "unsafe energy span"
            call skipped%observe(i,energy,tolerance,errors,mod(i,6)==0,period,matched)
            if (period/=0) error stop "cycle crossed a rejected sweep"
            if (mod(i,6)/=3) then
                call gap%observe(i,energy,tolerance,errors,.false.,period,matched)
                if (period/=0) error stop "cycle crossed a gap"
            end if
            call flat%observe(i,energy,tolerance,[one,one],.false.,period,matched)
            if (period/=0) error stop "flat errors"
            call noise%observe(i,energy,tolerance,errors*tolerance,.false.,period,matched)
            if (period/=0) error stop "near tolerance"
            call decaying%observe(i,energy,tolerance,errors*0.999_real64**i,.false.,period,matched)
            if (period/=0) error stop "shrinking errors"
        end do
    end subroutine

    subroutine test_norm_history()
        use scf_damping_control, only: norm_history
        type(norm_history) :: history(2)

        call history(1)%observe(10.0_real64)
        if (history(1)%large /= 1 .or. history(1)%rising /= 0) error stop "initial norm"
        call history(1)%observe(11.0_real64)
        call history(2)%observe(30.0_real64)
        call history(1)%observe(12.0_real64)
        if (history(1)%rising /= 2 .or. history(2)%rising /= 0) error stop "independent growth"
        call history(1)%observe(12.0_real64)
        if (history(1)%large /= 4 .or. history(1)%rising /= 0) error stop "flat norm"
        call history(1)%observe(9.0_real64)
        if (history(1)%large /= 0) error stop "norm reset"
    end subroutine

    subroutine test_adaptive()
        use scf_damping_control, only: damping_control
        use scf_policy, only: damping_policy
        use atomic_calculation_state, only: working_tolerance
        use scf_damping_factors, only: orbital_damping_factors
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels, previous_orbital_energy_changes
        use scf_iteration_state, only: radial_solution_methods
        use correlation_orbital_flags, only: is_correlation_orbital
        type(damping_control) :: control, relative_control
        logical :: evaluated
        integer :: i
        real(real64) :: weight

        settings = ""
        call configure_scf_policy(settings,invalid)
        if (invalid /= 0 .or. damping_policy /= "adaptive") error stop "adaptive input"
        call reset_scf_history()
        working_tolerance = tolerance
        orbital_principal_n(1) = 5
        orbital_symmetry_labels(1) = "f"
        orbital_damping_factors(1) = 0.25_real64
        orbital_energy_parameters(1) = one
        radial_solution_methods(1) = 3
        is_correlation_orbital(1) = .true.
        do i=1,5
            orbital_self_consistency_errors(1) = one
            call control%choose_weight(1,one,one,weight,evaluated)
            if (i==1 .and. abs(weight-0.125_real64)>epsilon(one)) error stop "adaptive relative start"
            call control%finish_sweep(i,tolerance)
        end do
        ! A large norm on a smaller update must not pair with the largest error.
        orbital_self_consistency_errors(1) = 64*one
        call control%choose_weight(1,9*one,one,weight,evaluated)
        orbital_self_consistency_errors(1) = one
        call control%choose_weight(1,20*one,one,weight,evaluated)
        call control%finish_sweep(6,tolerance)
        if (control%mode/=0) error stop "unpaired norm"
        orbital_self_consistency_errors(1) = 64*one
        call control%choose_weight(1,10*one,one,weight,evaluated)
        call control%finish_sweep(7,tolerance)
        if (control%mode/=1) error stop "missing rebound at threshold"
        previous_orbital_energy_changes(1) = one
        do i=8,27
            orbital_self_consistency_errors(1) = zero
            call control%choose_weight(1,one,one,weight,evaluated)
            if (.not.evaluated.or.abs(weight-0.5_real64)>epsilon(one)) error stop "recovery below tolerance"
            if (abs(previous_orbital_energy_changes(1))>zero) error stop "stale history"
            if (i>=26) then
                orbital_self_consistency_errors(1) = 64*tolerance
                call control%choose_weight(1,10*one,one,weight,evaluated)
            end if
            call control%finish_sweep(i,tolerance)
            if (i<27.and.control%mode/=1) error stop "premature escalation"
        end do
        call control%choose_weight(1,one,one,weight,evaluated)
        if (abs(weight-0.75_real64)>epsilon(one)) error stop "strong recovery"
        orbital_damping_factors(1) = -0.25_real64
        call control%choose_weight(1,one,one,weight,evaluated)
        if (abs(weight-0.25_real64)>epsilon(one)) error stop "pinned orbital"
        orbital_damping_factors(1) = zero
        orbital_self_consistency_errors(1) = zero
        radial_solution_methods(1) = 4
        call control%choose_weight(1,one,one,weight,evaluated)
        if (evaluated) error stop "method 4 override"
        radial_solution_methods(1) = 3
        is_correlation_orbital(1) = .false.
        call control%choose_weight(1,one,one,weight,evaluated)
        if (evaluated) error stop "spectroscopic override"
        ! The historical relative policy must not arm the recovery detector.
        settings(2) = "relative"
        call configure_scf_policy(settings,invalid)
        if (invalid/=0.or.damping_policy/="relative") error stop "relative input"
        is_correlation_orbital(1) = .true.
        do i=1,6
            orbital_self_consistency_errors(1) = merge(64*one,one,i==6)
            call relative_control%choose_weight(1,10*one,one,weight,evaluated)
            call relative_control%finish_sweep(i,tolerance)
        end do
        if (relative_control%mode/=0) error stop "relative entered recovery"
        settings = ""
        call configure_scf_policy(settings,invalid)
        if (damping_policy/="adaptive") error stop "default damping"
    end subroutine
end program scf_decisions
