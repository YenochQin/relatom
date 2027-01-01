program screening_probe
    use iso_fortran_env, only: int64, real64
    use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf, &
        ieee_get_underflow_mode, ieee_support_underflow_control, ieee_support_denormal
    use angular_screening, only: angular_convention, angular_identity, ci_identity, &
        small_angular_term, keep_angular_term, keep_angular_weight, &
        small_closed_shell_weight, intermediate_cutoff, emission_cutoff, angular_file_cutoff, &
        ci_angular_cutoff, hamiltonian_element_cutoff, require_finite
    use numeric_constants, only: quasispin_tolerance, occupation_bias, cg_denominator_guard, recurrence_weight_guard
    implicit none (type, external)
    character(16) :: group, injection
    real(real64) :: x, y, expected, direction
    integer :: sign_index
    logical :: legacy, gradual
    real(real64) :: subnormal, small, weight

    call get_command_argument(1,group)
    call get_command_argument(2,injection)
    if (len_trim(injection) > 0) then
        select case (injection)
        case ("nan")
            x = ieee_value(0.0_real64,ieee_quiet_nan)
            if (small_angular_term(x)) stop
        case ("keep_nan")
            x = ieee_value(0.0_real64,ieee_quiet_nan)
            if (keep_angular_term(x)) stop
        case ("infinity")
            x = ieee_value(0.0_real64,ieee_positive_inf)
            if (keep_angular_weight(x)) stop
        case ("negative")
            x = ieee_value(0.0_real64,ieee_negative_inf)
            if (small_closed_shell_weight(x)) stop
        case ("diagonal")
            x = ieee_value(0.0_real64,ieee_quiet_nan)
            call require_finite(x,"CI diagonal",3,7,7)
        end select
        stop
    end if

    legacy = group == "N1" .or. group == "NF"
    select case (group)
    case ("N1","NF")
        expected = 1.0e-8_real64
    case ("N10")
        expected = 1.0e-10_real64
    case ("N12")
        expected = 1.0e-12_real64
    case ("N14")
        expected = 1.0e-14_real64
    case ("Final","NoSkip","MatrixProbe")
        expected = 0.0_real64
    case default
        error stop "unknown group"
    end select
    if (group == "Final" .or. group == "MatrixProbe") then
        if (angular_convention /= 2) error stop "expected Final convention"
        if (any(angular_identity /= [2_int64,15_int64,0_int64,transfer(1.0e-12_real64,0_int64)])) &
            error stop "angular identity"
        if (any(ci_identity(:4) /= angular_identity) .or. ci_identity(5) /= 3_int64 .or. &
            ci_identity(6) /= transfer(hamiltonian_element_cutoff,0_int64)) error stop "CI identity"
    else
        if (angular_convention == 2) error stop "experimental convention collision"
    end if
    if (intermediate_cutoff /= expected) error stop "internal"
    if (emission_cutoff /= merge(1.0e-8_real64,1.0e-12_real64,group=="N1")) error stop "emission"
    if (angular_file_cutoff /= merge(1.0e-10_real64,1.0e-12_real64,group=="N1")) error stop "file"
    if (ci_angular_cutoff /= 1.0e-12_real64) error stop "CI angular"
    if (hamiltonian_element_cutoff /= merge(1.0e-6_real64,1.0e-12_real64,group=="MatrixProbe")) error stop "matrix"
    if (expected == 0.0_real64) then
        if (transfer(intermediate_cutoff,0_int64) /= 0_int64) error stop "expected positive zero cutoff"
        if (.not.ieee_support_denormal(expected)) error stop "binary64 subnormals unavailable"
        if (ieee_support_underflow_control(expected)) then
            call ieee_get_underflow_mode(gradual)
            write(*,'(a,l1)') "Gradual underflow: ", gradual
        end if
    end if
    if (any([quasispin_tolerance,occupation_bias,cg_denominator_guard,recurrence_weight_guard] /= 1.0e-8_real64)) &
        error stop "guard"
    do sign_index = -1,1,2
        direction = real(sign_index,real64)
        x = direction*expected
        if (expected == 0.0_real64) then
            if (small_angular_term(x) .neqv. (group /= "NoSkip")) error stop "zero exit"
            if (keep_angular_term(x) .neqv. (group == "NoSkip")) error stop "zero entry"
            subnormal = sign(transfer(1_int64,0.0_real64),direction)
            if (small_angular_term(subnormal)) error stop "discarded subnormal"
            if (.not.keep_angular_term(subnormal)) error stop "skipped subnormal"
            ! A sub-threshold factor can promote a term or cancel a larger one.
            small = direction*0.5_real64*emission_cutoff
            if (small_angular_term(small)) error stop "lost small multiplier"
            if (.not.keep_angular_term(small)) error stop "lost cancellation term"
            if (.not.keep_angular_weight(16.0_real64*small)) error stop "amplification"
            weight = direction*1.25_real64*emission_cutoff
            if (.not.keep_angular_weight(weight)) error stop "partial value"
            if (keep_angular_weight(weight-small)) error stop "cancellation"
        else
            if (small_angular_term(x) .eqv. legacy) error stop "internal equality"
            if (keep_angular_term(x)) error stop "strict equality"
            if (.not.small_angular_term(nearest(x,-direction))) error stop "internal below"
            if (small_angular_term(nearest(x,direction))) error stop "internal above"
            if (keep_angular_term(nearest(x,-direction))) error stop "strict below"
            if (.not.keep_angular_term(nearest(x,direction))) error stop "strict above"
        end if
        y = direction*emission_cutoff
        if (keep_angular_weight(y)) error stop "emission equality"
        if (keep_angular_weight(nearest(y,-direction))) error stop "emission below"
        if (.not.keep_angular_weight(nearest(y,direction))) error stop "emission above"
        y = direction*angular_file_cutoff
        if (small_closed_shell_weight(y) .eqv. (group=="N1")) error stop "closed shell equality"
        if (.not.small_closed_shell_weight(nearest(y,-direction))) error stop "closed shell below"
        if (small_closed_shell_weight(nearest(y,direction))) error stop "closed shell above"
        if (int(direction+0.5_real64*direction*occupation_bias) /= sign_index) error stop "signed conversion"
    end do
end program
