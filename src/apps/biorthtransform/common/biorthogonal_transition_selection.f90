module biorthogonal_transition_selection
    implicit none (type, external)

    ! Module state
    integer :: selected_initial_two_j_plus_one(40), selected_final_two_j_plus_one(40)
    integer :: selected_initial_j_count, selected_final_j_count, restrict_j_symmetries_flag
contains
    subroutine report_biorthogonal_inputs(report, pair, names)
        use run_report, only: terminal_report, stage_biorthogonal
        use biorthogonal_state_files, only: biorthogonal_pair, report_pair_inputs
        type(terminal_report), intent(inout) :: report
        type(biorthogonal_pair), intent(in) :: pair
        character(*), intent(in) :: names(2)
        character(512) :: text

        call report_pair_inputs(report, pair, names, include_transformed=.false.)
        if (.not.allocated(pair%result_directory)) return
        if (restrict_j_symmetries_flag == 0) then
            call report%field("J symmetries", "All")
        else
            write(text, "(*(i0,1x))") selected_initial_two_j_plus_one(:selected_initial_j_count)-1
            call report%field("Initial 2J", text)
            write(text, "(*(i0,1x))") selected_final_two_j_plus_one(:selected_final_j_count)-1
            call report%field("Final 2J", text)
        end if
        call report%stage(stage_biorthogonal)
    end subroutine report_biorthogonal_inputs
end module biorthogonal_transition_selection
