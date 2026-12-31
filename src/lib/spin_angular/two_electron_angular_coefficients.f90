! Suite entry points for CI, isotope and full-library consumers.
module two_electron_angular_coefficients
    use two_electron_shells, only: allows_two_electron_pair
    use selected_pair, only: screened_two_electron_angular_coefficients => evaluate_selected_pair
    implicit none (type,external)
    private
    public :: calculate_two_electron_angular_coefficients, screened_two_electron_angular_coefficients
    public :: calculate_coulomb_pair
contains
    subroutine calculate_coulomb_pair(column,row)
        use angular_coefficient_buffer_state, only: angular_coefficient_count
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        integer, intent(in) :: column,row
        angular_coefficient_count = 0
        call calculate_two_electron_angular_coefficients(column,row,calculate_closed_shell_mcp,0,1)
    end subroutine

    subroutine calculate_two_electron_angular_coefficients (bra_csf_index,ket_csf_index,coefficient_consumer, &
        & include_closed_shell_terms, &
        interaction_type, output_rank)
        use closed_shell_mcp, only: calculate_closed_shell_mcp

        ! Arguments. Interaction type 1 emits Coulomb V and type 2 emits Breit radial weights.
        procedure(calculate_closed_shell_mcp) :: coefficient_consumer
        integer, intent(in) :: bra_csf_index,ket_csf_index,include_closed_shell_terms,interaction_type
        integer, optional, intent(in) :: output_rank

        if (.not.allows_two_electron_pair(bra_csf_index,ket_csf_index)) return
        call screened_two_electron_angular_coefficients(bra_csf_index, ket_csf_index, coefficient_consumer, &
            include_closed_shell_terms,interaction_type,output_rank)
    end subroutine

end module two_electron_angular_coefficients
