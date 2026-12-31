! Shared choices for the EOL iteration. MPI supplies the same settings on all ranks.
module scf_policy
    use application_config, only: cfg_flag, cfg_int, cfg_text, config_error
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private

    integer, parameter, public :: choice_length = 32
    ! Defaults shared by serial and MPI.
    character(choice_length), parameter, public :: policy_defaults(*) = [character(choice_length) :: &
        "smooth", "adaptive", "scaled", "standard", "", "overlap"]
    ! The stopping rule is independent of the output selected by the driver.
    character(*), parameter :: default_stopping_mode = "joint"
    character(choice_length), public, protected :: stopping_mode = default_stopping_mode
    character(choice_length), public, protected :: correlation_phase = policy_defaults(6)
    character(choice_length), public, protected :: multiplier_policy = policy_defaults(1), &
        damping_policy = policy_defaults(2), extra_update_policy = policy_defaults(3)
    logical, public, protected :: guarded_radial_updates = policy_defaults(4)=="guarded"
    real(real64), public, protected :: fixed_weight = -1.0_real64
    public :: read_scf_settings, configure_scf_policy
    public :: resolve_default_phase
    public :: initial_extra_updates, update_damping, difference_weight
    public :: read_orthogonalization_order
contains
    subroutine read_orthogonalization_order(sort_by_error)
        logical, intent(out) :: sort_by_error
        sort_by_error = cfg_int("orthogonalization_order",1)==2
    end subroutine

    subroutine read_scf_settings(use_defaults, choices)
        logical, intent(out) :: use_defaults
        character(choice_length), intent(out) :: choices(size(policy_defaults))
        character(24), parameter :: keys(*) = [character(24) :: "multiplier_policy", "orbital_damping", &
            "extra_updates", "radial_protection", "stopping_mode", "correlation_phase"]
        integer :: invalid

        choices = policy_defaults
        ! Preserve omission through MPI broadcast until the EOL and orthogonality options are known.
        choices(6) = ""
        use_defaults = cfg_flag("default_settings",.true.)
        choices(1) = cfg_text("multiplier_policy",trim(policy_defaults(1)))
        choices(2) = cfg_text("orbital_damping",trim(policy_defaults(2)))
        choices(3) = cfg_text("extra_updates",trim(policy_defaults(3)))
        choices(4) = cfg_text("radial_protection",trim(policy_defaults(4)))
        choices(5) = cfg_text("stopping_mode")
        choices(6) = cfg_text("correlation_phase")
        call configure_scf_policy(choices,invalid)
        if (invalid/=0) call config_error(trim(keys(invalid)),"invalid SCF policy")
    end subroutine read_scf_settings

    subroutine resolve_default_phase(requested, eol, per_update)
        character(*), intent(in) :: requested
        logical, intent(in) :: eol, per_update

        ! Explicit overlap requests still go through the solver's compatibility checks.
        if (requested/="") return
        correlation_phase = policy_defaults(6)
        if (.not.eol.or..not.per_update) correlation_phase = "origin"
    end subroutine resolve_default_phase

    subroutine configure_scf_policy(choices, invalid)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        character(*), intent(in) :: choices(size(policy_defaults))
        integer, intent(out) :: invalid
        integer :: status, count
        character(choice_length) :: value

        invalid = 1
        multiplier_policy = choices(1)
        if (multiplier_policy == "") multiplier_policy = policy_defaults(1)
        select case (multiplier_policy)
        case ("sum","hybrid","smooth")
        case default
            return
        end select
        invalid = 2
        damping_policy = choices(2)
        if (damping_policy == "") damping_policy = policy_defaults(2)
        fixed_weight = -1.0_real64
        select case (damping_policy)
        case ("relative","adaptive","consecutive")
        case default
            if (index(damping_policy,"fixed=") /= 1) return
            value = damping_policy(7:)
            if (len_trim(value)==0 .or. verify(trim(value),"0123456789.") /= 0) return
            if (verify(trim(value),".") == 0 .or. index(value,".") /= index(value,".",back=.true.)) return
            read(value,*,iostat=status) fixed_weight
            if (status /= 0) return
            if (.not.ieee_is_finite(fixed_weight)) return
            if (fixed_weight < 0.0_real64 .or. fixed_weight >= 1.0_real64) return
        end select
        invalid = 3
        extra_update_policy = choices(3)
        if (extra_update_policy == "") extra_update_policy = policy_defaults(3)
        select case (extra_update_policy)
        case ("scaled","extended")
        case default
            if (verify(trim(extra_update_policy),"0123456789") /= 0) return
            read(extra_update_policy,*,iostat=status) count
            if (status /= 0) return
            if (count < 0 .or. count == huge(count)) return
        end select
        invalid = 4
        select case (choices(4))
        case ("")
            guarded_radial_updates = policy_defaults(4)=="guarded"
        case ("standard")
            guarded_radial_updates = .false.
        case ("guarded")
            guarded_radial_updates = .true.
        case default
            return
        end select
        invalid = 5
        select case (choices(5))
        case ("")
            stopping_mode = default_stopping_mode
        case ("legacy","joint","joint2","fixed")
            stopping_mode = choices(5)
        case default
            return
        end select
        invalid = 6
        correlation_phase = choices(6)
        if (correlation_phase=="") correlation_phase = policy_defaults(6)
        if (correlation_phase/="origin".and.correlation_phase/="overlap") return
        invalid = 0
    end subroutine configure_scf_policy

    integer function initial_extra_updates(varied, has_correlation) result(count)
        integer, intent(in) :: varied
        logical, intent(in) :: has_correlation

        count = 0
        if (varied <= 0) return
        select case (extra_update_policy)
        case ("scaled","extended")
            if (has_correlation) return
            count = varied/4
            if (extra_update_policy == "extended") count = count+4
        case default
            read(extra_update_policy,*) count
        end select
    end function initial_extra_updates

    ! The difference formula is singular at equal occupations. Smoothly
    ! interpolate only above the legacy cutoff, reaching full weight at 0.2.
    real(real64) function difference_weight(first, second) result(weight)
        real(real64), intent(in) :: first, second
        real(real64) :: contrast, t

        weight = 0.0_real64
        if (multiplier_policy == "sum") return
        if (min(first,second) <= 0.0_real64) return
        contrast = abs(first-second)/max(first,second)
        if (contrast <= 0.1_real64) return
        weight = 1.0_real64
        if (multiplier_policy == "smooth" .and. contrast < 0.2_real64) then
            t = (contrast-0.1_real64)/0.1_real64
            weight = t*t*(3.0_real64-2.0_real64*t)
        end if
    end function difference_weight

    subroutine update_damping(orbital, old_energy, factor)
        use orbital_csf_basis, only: orbital_energy_parameters, previous_orbital_energy_changes
        use scf_iteration_state, only: previous_damped_orbital, previous_damping_change
        integer, intent(in) :: orbital
        real(real64), intent(in) :: old_energy
        real(real64), intent(inout) :: factor
        real(real64) :: change

        if (fixed_weight >= 0.0_real64) then
            factor = fixed_weight
            return
        end if
        change = old_energy-orbital_energy_parameters(orbital)
        if (damping_policy == "relative" .or. damping_policy == "adaptive") then
            if (abs(old_energy) > 0.0_real64) then
                change = change/old_energy
            else
                change = 0.0_real64
            end if
            if (factor >= 0.0_real64) then
                if (previous_orbital_energy_changes(orbital)*change < -1.0e-4_real64) then
                    factor = 0.10_real64+0.90_real64*factor
                else
                    factor = 0.50_real64*factor
                end if
            end if
            previous_orbital_energy_changes(orbital) = change
        else
            if (factor >= 0.0_real64) then
                factor = 0.75_real64*factor
                if (previous_damped_orbital == orbital .and. previous_damping_change*change <= 0.0_real64) &
                    factor = 0.25_real64+factor
            end if
            previous_damped_orbital = orbital
            previous_damping_change = change
        end if
    end subroutine update_damping
end module scf_policy
