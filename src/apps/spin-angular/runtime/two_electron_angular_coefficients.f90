! The producer assembles closed-shell diagonal sums separately in MCDHF.
module two_electron_angular_coefficients
    use angular_coefficient_buffer_state, only: angular_coefficient_count
    use two_electron_shells, only: allows_two_electron_pair, accumulate_shell_terms
    use two_electron_output, only: pair_terms
    implicit none (type,external)
    private
    public :: calculate_coulomb_pair
contains
    subroutine calculate_coulomb_pair(column,row)
        integer, intent(in) :: column,row
        type(pair_terms) :: terms

        if (allows_two_electron_pair(column,row)) call accumulate_shell_terms(terms,column,row)
        angular_coefficient_count = terms%count
    end subroutine
end module two_electron_angular_coefficients
