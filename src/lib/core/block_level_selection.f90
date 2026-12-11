! Read the requested ASF indices for each symmetry block and record the largest index needed.
module block_level_selection
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_block_level_selection
contains
    subroutine read_block_level_selection(block_labels, abort_handler)
        ! Module dependencies
        use calculation_file_units, only: calculation_log_unit, ensure_calculation_log
        use atomic_calculation_state, only: requested_level_indices, selected_level_count
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
        use input_error_handling, only: fail_input_io
        use level_selection_parser, only: parse_level_selection, no_levels_selected
        implicit none (type, external)

        ! Arguments
        character(len=8), intent(in) :: block_labels(*)
        interface
            subroutine abort_handler()
                implicit none (type, external)
            end subroutine abort_handler
        end interface
        optional :: abort_handler

        ! Local declarations
        integer :: display_block_index, block_index, block_csf_count, previous_selection_count, input_status, parse_status
        character(len=256) :: selection_input
        character(len=128) :: selection_error

        write (output_unit, *) "There are ", symmetry_block_count, " symmetry blocks. Columns: ", &
            "block index, angular momentum J/parity, configuration state function count."
        write (output_unit, "( 4(I3, 1X, A, I8, 5X) )") (display_block_index,trim(block_labels(display_block_index)), &
            & csf_counts_by_block(display_block_index),display_block_index=1&
            ,symmetry_block_count)

        eigenvector_counts_by_block = 0
        highest_selected_level_by_block = 0

        write (output_unit, *)
        write (output_unit, *) "Enter the atomic state function indices for each symmetry block"
        write (output_unit, *) "Select at least one eigenstate in each block."

        selected_level_count = 0
        do block_index = 1, symmetry_block_count
            block_csf_count = csf_counts_by_block(block_index)
            write (output_unit, *) "Block ", block_index, "  block_csf_count = ", block_csf_count, "  J/parity = ", &
                trim(block_labels(block_index))

            previous_selection_count = selected_level_count
            parse_status = no_levels_selected
            call flush_answer_prompt()
            read (input_unit, "(A)", iostat=input_status) selection_input
            write (output_unit, "(a)") ""
            if (input_status == 0) then
                call ensure_calculation_log()
                write (calculation_log_unit, "(A)") trim(selection_input)
                call parse_level_selection (selected_level_count, block_csf_count, selection_input, parse_status)
            end if
            if (parse_status /= 0) then
                write (selection_error, '(A,I0,A,A,A,I0,A)') "Block ", &
                    block_index, " (", trim(adjustl(block_labels(block_index))), &
                    ") requires at least one valid atomic state function index in [1,", block_csf_count, "]."
                if (parse_status == no_levels_selected) selection_error = "Missing level selection. "//trim(selection_error)
                call fail_input_io(input_status, input_unit, selection_error, abort_handler)
            end if
            eigenvector_counts_by_block(block_index) = selected_level_count - previous_selection_count
            highest_selected_level_by_block(block_index) = &
                maxval(requested_level_indices(previous_selection_count + 1:selected_level_count))
        end do
    end subroutine read_block_level_selection
end module block_level_selection
