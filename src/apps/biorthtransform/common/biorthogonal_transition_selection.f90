module biorthogonal_transition_selection
    implicit none (type, external)

    ! Module state
    integer :: selected_initial_two_j_plus_one(40), selected_final_two_j_plus_one(40)
    integer :: selected_initial_j_count, selected_final_j_count, restrict_j_symmetries_flag
contains
    subroutine report_biorthogonal_inputs(report, pair)
        use run_report, only: terminal_report, stage_biorthogonal
        use biorthogonal_state_files, only: biorthogonal_pair, report_pair_inputs
        type(terminal_report), intent(inout) :: report
        type(biorthogonal_pair), intent(in) :: pair

        call report_pair_inputs(report)
        if (.not.allocated(pair%result_directory)) return
        call report%stage(stage_biorthogonal)
    end subroutine report_biorthogonal_inputs
end module biorthogonal_transition_selection
