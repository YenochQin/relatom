! SCF decisions shared by the serial and distributed orbital sweeps.
module scf_stopping
    use, intrinsic :: iso_fortran_env, only: real64, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)
    private

    integer, parameter, public :: energy_disabled = 0, energy_first = 1, energy_zero = 2, &
        energy_failed = 3, energy_passed = 4, energy_invalid = -1
    public :: scf_energy_test, scf_stop_reason, write_scf_stop, valid_scf_tolerance

contains

    pure logical function valid_scf_tolerance(tolerance)
        real(real64), intent(in) :: tolerance

        valid_scf_tolerance = ieee_is_finite(tolerance)
        if (valid_scf_tolerance) valid_scf_tolerance = tolerance > 0.0_real64
    end function valid_scf_tolerance

    pure integer function scf_energy_test(iteration, energy, previous, tolerance) result(status)
        integer, intent(in) :: iteration
        real(real64), intent(in) :: energy, previous, tolerance
        real(real64) :: threshold, difference

        status = energy_invalid
        if (.not. valid_scf_tolerance(tolerance)) return
        if (.not. ieee_is_finite(energy) .or. .not. ieee_is_finite(previous)) return
        ! The initial diagonalization does not count as a completed sweep.
        if (iteration <= 1) then
            status = energy_first
            return
        end if
        if (abs(energy) <= 0.0_real64) then
            status = energy_zero
            return
        end if

        status = energy_failed
        threshold = 0.001_real64*tolerance
        ! Opposite signs cannot pass a relative bound <= 1. Avoid overflow
        ! in the subtraction and in a quotient with a very small denominator.
        if ((energy < 0.0_real64) .neqv. (previous < 0.0_real64)) then
            if (threshold <= 1.0_real64) return
            difference = abs(previous)
            threshold = threshold - 1.0_real64
        else
            difference = abs(energy - previous)
        end if
        if (difference <= 0.0_real64) then
            if (threshold > 0.0_real64) status = energy_passed
            return
        end if
        ! Such a quotient exceeds even 0.001 * huge(tolerance). Use
        ! exponents so speculative multiplication cannot raise overflow.
        if (exponent(difference) - exponent(energy) >= maxexponent(energy)-1) return
        if (difference/abs(energy) < threshold) status = energy_passed
    end function scf_energy_test

    pure function scf_stop_reason(frozen, orbital_passed, energy_status) result(reason)
        logical, intent(in) :: frozen, orbital_passed
        integer, intent(in) :: energy_status
        character(8) :: reason

        if (energy_status == energy_invalid) then
            reason = "invalid"
        else if (frozen) then
            reason = "frozen"
        else if (orbital_passed .and. energy_status == energy_passed) then
            reason = "both"
        else if (orbital_passed) then
            reason = "orbital"
        else if (energy_status == energy_passed) then
            reason = "energy"
        else
            reason = "limit"
        end if
    end function scf_stop_reason

    subroutine write_scf_stop(iteration, fixed, errors, tolerance, orbital_passed, energy_status)
        integer, intent(in) :: iteration, energy_status
        logical, intent(in) :: fixed(:), orbital_passed
        real(real64), intent(in) :: errors(:), tolerance
        character(8), parameter :: labels(0:4) = [character(8) :: "disabled", "first", "zero", "failed", "passed"]
        real(real64) :: maximum_error

        maximum_error = 0.0_real64
        if (any(.not. fixed)) maximum_error = maxval(errors, mask=.not. fixed)
        write(output_unit,'(a,a,a,i0,a,a,/,2(a,es24.16e3))') "SCF stop reason=", &
            trim(scf_stop_reason(all(fixed),orbital_passed,energy_status)), " iteration=",iteration, &
            " energy=",trim(labels(energy_status)), " max_error=",maximum_error, " tolerance=",tolerance
    end subroutine write_scf_stop
end module scf_stopping
