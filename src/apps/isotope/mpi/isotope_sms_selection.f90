module isotope_sms_selection
    use two_electron_angular_coefficients, only: screened_two_electron_angular_coefficients
    use closed_shell_mcp, only: calculate_rank_one_closed_shell_mcp
    implicit none (type, external)
    private
    public :: select_sms_terms
contains
    subroutine select_sms_terms(column,row,closed_shell)
        integer, intent(in) :: column,row,closed_shell
        call screened_two_electron_angular_coefficients(column,row,calculate_rank_one_closed_shell_mcp, &
            closed_shell,interaction_type=1,output_rank=1)
    end subroutine
end module isotope_sms_selection
