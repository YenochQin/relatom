! Generate angular coefficients for direct and exchange Coulomb terms involving closed subshells.
module closed_shell_mcp
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_closed_shell_mcp, calculate_rank_one_closed_shell_mcp
contains
    subroutine calculate_closed_shell_mcp(bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, &
        ket_shell_position)
        integer, intent(in) :: bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, ket_shell_position

        call emit_closed_shell_mcp(bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, ket_shell_position)
    end subroutine calculate_closed_shell_mcp

    subroutine calculate_rank_one_closed_shell_mcp(bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, &
        ket_shell_position)
        integer, intent(in) :: bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, ket_shell_position

        call emit_closed_shell_mcp(bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, &
            ket_shell_position, output_rank=1)
    end subroutine calculate_rank_one_closed_shell_mcp

    subroutine emit_closed_shell_mcp(bra_csf_index, ket_csf_index, bra_shell_position, orbital_list_selector, &
        ket_shell_position, output_rank)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use orbital_csf_basis, only: orbital_kappa
        use csf_pair_angular_state, only: peel_orbital_indices, core_orbital_indices, bra_occupations
        use mcp_coefficient_output, only: buffer_mcp_coefficient
        use relativistic_three_j, only: relativistic_three_j_value
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_csf_index
        integer, intent(in) :: ket_csf_index
        integer, intent(in) :: bra_shell_position
        integer, intent(in) :: orbital_list_selector
        integer, intent(in) :: ket_shell_position

        integer, optional, intent(in) :: output_rank

        ! Local declarations
        real(real64), parameter :: coefficient_cutoff = 1.0e-10_real64
        logical :: rank_one_only
        integer :: first_orbital,second_orbital,swap_orbital,first_kappa,first_abs_kappa,first_occupation,maximum_rank, &
            & tensor_rank,second_kappa,second_abs_kappa,second_occupation,minimum_rank
        real(real64) :: mcp_coefficient,occupation_factor,three_j_symbol
        rank_one_only = .false.
        if (present(output_rank)) rank_one_only = output_rank == 1
        if (orbital_list_selector == 2) then
            first_orbital = core_orbital_indices(bra_shell_position)
        else
            first_orbital = peel_orbital_indices(bra_shell_position)
        end if
        second_orbital = core_orbital_indices(ket_shell_position)
        if (first_orbital > second_orbital) then
            swap_orbital = first_orbital
            first_orbital = second_orbital
            second_orbital = swap_orbital
        end if
        first_kappa = orbital_kappa(first_orbital)
        first_abs_kappa = iabs(first_kappa)
        first_occupation = bra_occupations(first_orbital)
        ! Equivalent electrons use pair counting for the monopole and only even higher ranks.
        if (first_orbital == second_orbital) then
            if (rank_one_only) return
            mcp_coefficient = real(first_occupation*(first_occupation - 1)/2, kind=real64)
            call buffer_mcp_coefficient (bra_csf_index, ket_csf_index, first_orbital, second_orbital, first_orbital, &
                & second_orbital, 0, &
                & mcp_coefficient, output_rank)
            maximum_rank = first_abs_kappa + first_abs_kappa - 2
            if (maximum_rank <= 0) return
            occupation_factor = real(first_occupation*first_occupation/2, kind=real64)
            do tensor_rank = 2, maximum_rank, 2
                three_j_symbol = relativistic_three_j_value(first_kappa,tensor_rank,first_kappa)
                mcp_coefficient = -occupation_factor*three_j_symbol*three_j_symbol
                if (abs(mcp_coefficient) < coefficient_cutoff) cycle
                call buffer_mcp_coefficient (bra_csf_index, ket_csf_index, first_orbital, second_orbital, first_orbital, &
                    & second_orbital, &
                    & tensor_rank, mcp_coefficient, output_rank)
            end do
        else
            second_kappa = orbital_kappa(second_orbital)
            second_abs_kappa = abs(second_kappa)
            second_occupation = bra_occupations(second_orbital)
            occupation_factor = real(first_occupation*second_occupation, kind=real64)
            if (.not. rank_one_only) then
                call buffer_mcp_coefficient(bra_csf_index, ket_csf_index, first_orbital, second_orbital, &
                    first_orbital, second_orbital, 0, occupation_factor, output_rank)
            end if
            ! The exchange ranks start at the triangle bound with the parity required by the orbital pair.
            minimum_rank = abs(first_abs_kappa - second_abs_kappa)
            maximum_rank = first_abs_kappa + second_abs_kappa - 1
            if (first_kappa*second_kappa < 0) minimum_rank = minimum_rank + 1
            if (rank_one_only) then
                if (minimum_rank /= 1 .or. maximum_rank < 1) return
                maximum_rank = 1
            end if
            do tensor_rank = minimum_rank, maximum_rank, 2
                three_j_symbol = relativistic_three_j_value(first_kappa,tensor_rank,second_kappa)
                mcp_coefficient = -occupation_factor*three_j_symbol*three_j_symbol
                if (abs(mcp_coefficient) < coefficient_cutoff) cycle
                call buffer_mcp_coefficient (bra_csf_index, ket_csf_index, first_orbital, second_orbital, second_orbital, &
                    & first_orbital, &
                    & tensor_rank, mcp_coefficient, output_rank)
            end do
        end if
        return
    end subroutine emit_closed_shell_mcp
end module closed_shell_mcp
