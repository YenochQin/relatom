! Shared choices for the EOL iteration. MPI supplies the same settings on all ranks.
module scf_policy
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    implicit none (type, external)
    private

    integer, parameter, public :: choice_length = 32
    character(32), parameter, public :: option_names(*) = [character(32) :: &
        "RELATOM_SCF_MULTIPLIER", "RELATOM_SCF_DAMPING", "RELATOM_SCF_EXTRA_UPDATES"]
    character(choice_length), public, protected :: multiplier_policy = "smooth", damping_policy = "relative", &
        extra_update_policy = "scaled"
    real(real64), public, protected :: fixed_weight = -1.0_real64
    public :: read_scf_policy, write_scf_policy, configure_scf_policy, initial_extra_updates, update_damping, difference_weight
contains
    subroutine read_scf_policy(choices)
        character(choice_length), intent(out) :: choices(3)
        integer :: i, status

        do i=1,size(choices)
            call get_environment_variable(option_names(i),choices(i),status=status)
            if (status == 1) choices(i) = ""
            if (status < 0 .or. status > 1) choices(i) = "invalid"
        end do
    end subroutine read_scf_policy

    subroutine write_scf_policy()
        write(output_unit,'(4a)') "SCF policy multiplier=",trim(multiplier_policy)," damping=",trim(damping_policy)
        write(output_unit,'(2a)') "SCF extra_updates=",trim(extra_update_policy)
    end subroutine write_scf_policy

    subroutine configure_scf_policy(choices, invalid)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        character(*), intent(in) :: choices(3)
        integer, intent(out) :: invalid
        integer :: status, count
        character(choice_length) :: value

        invalid = 1
        multiplier_policy = choices(1)
        if (multiplier_policy == "") multiplier_policy = "smooth"
        select case (multiplier_policy)
        case ("sum","hybrid","smooth")
        case default
            return
        end select
        invalid = 2
        damping_policy = choices(2)
        if (damping_policy == "") damping_policy = "relative"
        fixed_weight = -1.0_real64
        select case (damping_policy)
        case ("relative","consecutive")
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
        if (extra_update_policy == "") extra_update_policy = "scaled"
        select case (extra_update_policy)
        case ("scaled","extended")
        case default
            if (verify(trim(extra_update_policy),"0123456789") /= 0) return
            read(extra_update_policy,*,iostat=status) count
            if (status /= 0) return
            if (count < 0 .or. count == huge(count)) return
        end select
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
        if (damping_policy == "relative") then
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
