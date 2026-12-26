! Select which J symmetries to transform for the validated state pair.
module select_biorthogonal_symmetries_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: select_biorthogonal_symmetries
contains

    subroutine select_biorthogonal_symmetries()
        ! Module dependencies
        use mpi_io_errors, only: fail_input_io_mpi
        use, intrinsic :: iso_fortran_env, only: output_unit
        use biorthogonal_transition_selection, only: selected_initial_two_j_plus_one, selected_final_two_j_plus_one, &
            selected_initial_j_count, selected_final_j_count, restrict_j_symmetries_flag
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        implicit none (type, external)

        ! Local declarations
        integer :: selected_symmetry_index
        logical :: transform_all_symmetries
        transform_all_symmetries = read_yes_no("Transformation of all J symmetries? (y/n)", abort_handler=terminal_abort)
        if (transform_all_symmetries) then
            restrict_j_symmetries_flag = 0
        else
            restrict_j_symmetries_flag = 1
            write (output_unit, *) " Number of initial state J symmetries to be transformed"
            call flush_answer_prompt()
            read (*, *) selected_initial_j_count
            write (output_unit, "(a)") ""
            if (selected_initial_j_count < 0 .or. selected_initial_j_count > size(selected_initial_two_j_plus_one)) &
                call fail_input_io_mpi(0, -1, "Invalid number of selected J symmetries")
            write (output_unit, *) " Give the J symmetries in the form 2*J"
            call flush_answer_prompt()
            read (*, *) (selected_initial_two_j_plus_one(selected_symmetry_index),selected_symmetry_index=1, &
                selected_initial_j_count)
            write (output_unit, "(a)") ""
            selected_initial_two_j_plus_one(:selected_initial_j_count) = &
                selected_initial_two_j_plus_one(:selected_initial_j_count) + 1
            write (output_unit, *) " Number of final state J symmetries to be transformed"
            call flush_answer_prompt()
            read (*, *) selected_final_j_count
            write (output_unit, "(a)") ""
            if (selected_final_j_count < 0 .or. selected_final_j_count > size(selected_final_two_j_plus_one)) &
                call fail_input_io_mpi(0, -1, "Invalid number of selected J symmetries")
            write (output_unit, *) " Give the J symmetries in the form 2*J"
            call flush_answer_prompt()
            read (*, *) (selected_final_two_j_plus_one(selected_symmetry_index),selected_symmetry_index=1,selected_final_j_count)
            write (output_unit, "(a)") ""
            selected_final_two_j_plus_one(:selected_final_j_count) = selected_final_two_j_plus_one(:selected_final_j_count) + 1
        end if

        return
    end subroutine select_biorthogonal_symmetries
end module select_biorthogonal_symmetries_interface
