module selected_pair
    use two_electron_interactions, only: evaluate_pair
    use two_electron_output, only: pair_terms
    implicit none (type, external)
    private
    public :: evaluate_selected_pair
contains
    subroutine evaluate_selected_pair(bra_csf_index,ket_csf_index,coefficient_consumer, &
        & include_closed_shell_terms, &
        interaction_type, output_rank)
        use angular_coefficient_buffer_state, only: angular_coefficient_count
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        procedure(calculate_closed_shell_mcp) :: coefficient_consumer
        integer, intent(in) :: bra_csf_index,ket_csf_index,include_closed_shell_terms,interaction_type
        integer, optional, intent(in) :: output_rank
        type(pair_terms) :: terms
        terms = pair_terms(interaction_type,bra_csf_index,ket_csf_index,angular_coefficient_count)
        call evaluate_pair(terms,coefficient_consumer,include_closed_shell_terms,output_rank)
        angular_coefficient_count=terms%count
    end subroutine
end module selected_pair
