! Shared choices for the EOL iteration. MPI supplies the same settings on all ranks.
module scf_policy
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    implicit none (type, external)
    private

    integer, parameter, public :: choice_length = 32
    ! Build-time defaults, shared by serial and MPI. Only an explicit
    ! request at the settings prompt opens the policy dialogue.
    character(choice_length), parameter, public :: policy_defaults(*) = [character(choice_length) :: &
        "smooth", "adaptive", "scaled", "standard", "", "overlap"]
    ! A blank fifth field selects the default without enabling detailed diagnostics.
    character(*), parameter :: default_stopping_mode = "joint"
    character(choice_length), public, protected :: stopping_mode = default_stopping_mode
    character(choice_length), public, protected :: correlation_phase = policy_defaults(6)
    logical, public, protected :: detailed_scf = .false.
    character(choice_length), public, protected :: multiplier_policy = policy_defaults(1), &
        damping_policy = policy_defaults(2), extra_update_policy = policy_defaults(3)
    logical, public, protected :: guarded_radial_updates = policy_defaults(4)=="guarded"
    real(real64), public, protected :: fixed_weight = -1.0_real64
    public :: read_scf_settings, record_scf_settings, write_scf_policy, configure_scf_policy
    public :: resolve_default_phase
    public :: initial_extra_updates, update_damping, difference_weight
    public :: read_orthogonalization_order
contains
    subroutine read_orthogonalization_order(defaults,sort_by_error,abort_handler)
        use iso_fortran_env, only: input_unit,error_unit
        use input_error_handling, only: abort_input, fail_input_io, flush_answer_prompt
        logical, intent(in) :: defaults
        logical, intent(out) :: sort_by_error
        procedure(abort_input), optional :: abort_handler
        integer :: choice,status

        sort_by_error = .false.
        if (defaults) return
        do
            write(output_unit,'(a)') " Orthonormalization order?", "      1 -- Update order", &
                "      2 -- Order by self-consistency"
            call flush_answer_prompt()
            read(input_unit,*,iostat=status) choice
            if (status/=0) call fail_input_io(status,-1,"Orthonormalization order",abort_handler)
            write(output_unit,'(a)') ""
            if (choice==1.or.choice==2) exit
            write(error_unit,'(a)') "Warning [Input] Choose orthonormalization order 1 or 2."
        end do
        sort_by_error = choice==2
    end subroutine

    subroutine read_scf_settings(use_defaults, choices, abort_handler)
        use, intrinsic :: iso_fortran_env, only: input_unit, error_unit, iostat_end
        use input_error_handling, only: abort_input, fail_input_answer, flush_answer_prompt, read_input_record
        logical, intent(out) :: use_defaults
        character(choice_length), intent(out) :: choices(size(policy_defaults))
        procedure(abort_input), optional :: abort_handler
        character(72), parameter :: questions(*) = [character(72) :: &
            "SCF multiplier (smooth, hybrid, sum)", &
            "Orbital damping (adaptive, relative, consecutive, fixed=0.25)", &
            "Extra updates (scaled, extended, nonnegative integer)", &
            "Correlation radial protection (standard, guarded)"]
        character(:), allocatable :: answer
        integer :: i, invalid

        choices = policy_defaults
        ! Preserve omission through MPI broadcast until the EOL and orthogonality options are known.
        choices(6) = ""
        call configure_scf_policy(choices,invalid)
        if (invalid /= 0) call fail_input_answer(0,"SCF policy defaults",abort_handler)
        do
            call ask("Default settings? (y/n, p for SCF policy, s for stopping and diagnostics, f for phase)")
            if (len(answer)>0) answer = answer(1:1)
            select case (answer)
            case ("y","Y","n","N")
                exit
            case ("f","F")
                do
                    call ask("Correlation phase (overlap, origin) ["//trim(policy_defaults(6))//"]")
                    if (len(answer)==0) answer = policy_defaults(6)
                    if (len(answer)<=choice_length) then
                        choices(6) = answer
                        call configure_scf_policy(choices,invalid)
                        if (invalid==0) exit
                    end if
                    write(error_unit,'(a)') "Invalid correlation phase. Please try again."
                end do
                cycle
            case ("s","S")
                do
                    call ask("SCF stopping (legacy, joint, joint2, fixed) ["//default_stopping_mode//"]")
                    if (len(answer)==0) answer = default_stopping_mode
                    if (len(answer)<=choice_length) then
                        choices(5) = answer
                        call configure_scf_policy(choices,invalid)
                        if (invalid==0) exit
                    end if
                    write(error_unit,'(a)') "Invalid stopping mode. Please try again."
                end do
                cycle
            case ("p","P")
                write(output_unit,'(a)') "Press Enter to use the value in brackets."
                do i=1,size(questions)
                    do
                        call ask(trim(questions(i))//" ["//trim(policy_defaults(i))//"]")
                        if (len(answer) <= choice_length) then
                            choices(i) = answer
                            if (len(answer)==0) choices(i) = policy_defaults(i)
                            call configure_scf_policy(choices,invalid)
                            if (invalid == 0) exit
                        end if
                        write(error_unit,'(a)') "Invalid choice. Please try again."
                    end do
                end do
                do
                    call ask("Use defaults for the remaining settings? (y/n)")
                    if (any(answer == ["y","Y","n","N"])) exit
                    write(error_unit,'(a)') "Enter y or n."
                end do
                exit
            case default
                write(error_unit,'(a)') "Enter y, n, p, s or f."
            end select
        end do
        use_defaults = answer=="y" .or. answer=="Y"
    contains
        subroutine ask(prompt)
            character(*), intent(in) :: prompt
            character(256) :: message
            integer :: status

            write(output_unit,'(a)') prompt
            call flush_answer_prompt()
            call read_input_record(input_unit,answer,status,message)
            if (status /= 0 .and. .not.(status == iostat_end .and. len(answer)>0)) &
                call fail_input_answer(status,prompt,abort_handler)
            write(output_unit,'(a)') ""
            status = index(answer,"!")
            if (status>0) answer = answer(:status-1)
            answer = trim(adjustl(answer))
        end subroutine ask
    end subroutine read_scf_settings

    subroutine record_scf_settings(unit, use_defaults, choices)
        integer, intent(in) :: unit
        logical, intent(in) :: use_defaults
        character(*), intent(in) :: choices(size(policy_defaults))
        integer :: i

        if (choices(5)/="") then
            write(unit,'(a)') "s            ! SCF stopping and diagnostics"
            write(unit,'(a)') trim(choices(5))
        end if
        if (choices(6)/="") then
            write(unit,'(a)') "f            ! Correlation phase"
            write(unit,'(a)') trim(choices(6))
        end if
        if (any(choices(:4) /= policy_defaults(:4))) then
            write(unit,'(a)') "p            ! SCF policy"
            do i=1,4
                write(unit,'(a)') trim(choices(i))
            end do
        end if
        write(unit,'(a)') merge("y","n",use_defaults)//"            ! Default settings"
    end subroutine record_scf_settings

    subroutine resolve_default_phase(requested, eol, per_update)
        character(*), intent(in) :: requested
        logical, intent(in) :: eol, per_update

        ! Explicit overlap requests still go through the solver's compatibility checks.
        if (requested/="") return
        correlation_phase = policy_defaults(6)
        if (.not.eol.or..not.per_update) correlation_phase = "origin"
    end subroutine resolve_default_phase

    subroutine write_scf_policy()
        write(output_unit,'(4a)') "SCF policy multiplier=",trim(multiplier_policy)," damping=",trim(damping_policy)
        write(output_unit,'(2a)') "SCF extra_updates=",trim(extra_update_policy)
        write(output_unit,'(2a)') "SCF stopping mode=",trim(stopping_mode)
        write(output_unit,'(2a)') "SCF correlation_phase=",trim(correlation_phase)
        if (guarded_radial_updates) write(output_unit,'(a)') "SCF correlation radial guard enabled"
    end subroutine write_scf_policy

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
            detailed_scf = .false.
        case ("legacy","joint","joint2","fixed")
            stopping_mode = choices(5)
            detailed_scf = .true.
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
