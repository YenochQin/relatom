! Contract rank-one SMS terms in emission order for both generated and cached data.
module sms_contraction
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_count
    use eigenstate_expansions, only: csf_mixing_coefficients
    use isotope_shift_options, only: leading_sms_by_level, total_sms_by_level
    implicit none (type, external)
    private
    public :: sms_pair_weights, contract_sms_term

    ! Local to one traversal. Consecutive angular terms often share a CSF pair.
    type :: sms_pair_weights
        private
        integer :: column = 0, row = 0
        real(real64), allocatable :: product(:)
    end type
contains
    subroutine contract_sms_term(pair, column, row, coefficient, a, b, c, d, vinti, corrected)
        type(sms_pair_weights), intent(inout) :: pair
        integer, intent(in) :: column, row, a, b, c, d
        real(real64), intent(in) :: coefficient
        real(real64), intent(in) :: vinti(max_orbitals,max_orbitals), corrected(max_orbitals,max_orbitals)

        integer :: level, offset
        real(real64) :: weight, leading_radial, recoil_radial, leading_element, total_element
        real(real64) :: leading_contribution, total_contribution

        ! Preserve the MPI grouping, including the placement of the factor 1/2.
        leading_radial = vinti(a,c) * vinti(b,d)
        recoil_radial = (corrected(a,c) * vinti(b,d) + corrected(b,d) * vinti(a,c)) / 2.0_real64
        if (leading_radial == 0.0_real64 .and. recoil_radial == 0.0_real64) return
        leading_element = -coefficient * leading_radial
        total_element = -coefficient * recoil_radial

        if (column /= pair%column .or. row /= pair%row) then
            if (.not. allocated(pair%product)) allocate(pair%product(active_level_count))
            weight = merge(1.0_real64, 2.0_real64, column == row)
            do level = 1, active_level_count
                offset = (level-1)*csf_count
                pair%product(level) = weight * csf_mixing_coefficients(column+offset) * csf_mixing_coefficients(row+offset)
            end do
            pair%column = column
            pair%row = row
        end if

        do level = 1, active_level_count
            leading_contribution = pair%product(level) * leading_element
            total_contribution = pair%product(level) * total_element
            leading_sms_by_level(level) = leading_sms_by_level(level) + leading_contribution
            total_sms_by_level(level) = total_sms_by_level(level) + total_contribution
        end do
    end subroutine contract_sms_term
end module sms_contraction
