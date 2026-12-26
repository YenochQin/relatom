! Read the requested ASF indices for each symmetry block and record the largest index needed.
module block_level_selection
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_block_level_selection, report_symmetry_blocks, report_selected_blocks
contains
    ! Confirm the selection after the last prompt. Root numbers are local to a symmetry block.
    subroutine report_selected_blocks(report, labels, selected, weights)
        use iso_fortran_env, only: real64
        use run_report, only: terminal_report
        use atomic_calculation_state, only: requested_level_indices
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, symmetry_block_count
        type(terminal_report), intent(in) :: report
        character(*), intent(in) :: labels(:)
        logical, intent(in) :: selected
        real(real64), optional, intent(in) :: weights(:)
        character(96) :: text
        integer :: block, root, index

        index = 0
        do block = 1, symmetry_block_count
            write(text, "(i0,3a,i0)") block, "  J/parity = ", trim(adjustl(labels(block))), &
                "  CSFs = ", csf_counts_by_block(block)
            call report%field("Block", text)
            if (.not. selected) cycle
            if (eigenvector_counts_by_block(block) == 0) call report%field("  ASF roots", "None")
            do root = 1, eigenvector_counts_by_block(block)
                index = index + 1
                if (present(weights)) then
                    write(text, "(i0,a,es24.16e3)") requested_level_indices(index), "  EOL weight = ", weights(index)
                else
                    write(text, "(i0)") requested_level_indices(index)
                end if
                call report%field("  ASF root", text)
            end do
        end do
    end subroutine

    subroutine report_symmetry_blocks(block_labels)
        use, intrinsic :: iso_fortran_env, only: output_unit
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        character(8), intent(in) :: block_labels(*)
        integer :: block

        if (symmetry_block_count == 1) then
            write (output_unit, "(a,/)") "There is 1 symmetry block."
        else
            write (output_unit, "(a,i0,a,/)") "There are ", symmetry_block_count, " symmetry blocks."
        end if
        write (output_unit, "(a)") "Columns: block index,   J/parity,    CSF count."
        do block = 1, symmetry_block_count
            write (output_unit, "(i17,a12,i16)") block, trim(adjustl(block_labels(block))), csf_counts_by_block(block)
        end do
    end subroutine report_symmetry_blocks

    subroutine read_block_level_selection(block_labels, options, check_mixing_offsets, abort_handler)
        ! Module dependencies
        use calculation_file_units, only: calculation_log_unit, ensure_calculation_log
        use atomic_calculation_state, only: requested_level_indices, selected_level_count
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
        use input_error_handling, only: fail_input_io
        use solver_dimensions, only: davidson_options, davidson_workspace_size, block_offsets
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
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: check_mixing_offsets

        ! Local declarations
        integer :: block_index, block_csf_count, previous_selection_count, input_status, parse_status
        integer :: roots, limit, total, invalid_block, max_root
        character(len=256) :: selection_input
        character(len=128) :: selection_error

        eigenvector_counts_by_block = 0
        highest_selected_level_by_block = 0

        write (output_unit, *)
        write (output_unit, *) "Enter the atomic state function indices for each symmetry block"
        write (output_unit, *) "Select at least one eigenstate in each block."

        selected_level_count = 0
        do block_index = 1, symmetry_block_count
            block_csf_count = csf_counts_by_block(block_index)
            write (output_unit, "(a,i0,a,i0,2a)") "Block ", block_index, "  block_csf_count = ", block_csf_count, "  J/parity = ", &
                trim(adjustl(block_labels(block_index)))

            max_root = options%initial_order(block_csf_count)
            previous_selection_count = selected_level_count
            parse_status = no_levels_selected
            call flush_answer_prompt()
            read (input_unit, "(A)", iostat=input_status) selection_input
            write (output_unit, "(a)") ""
            if (input_status == 0) then
                call ensure_calculation_log()
                write (calculation_log_unit, "(A)") trim(selection_input)
                call parse_level_selection (selected_level_count, max_root, selection_input, parse_status)
            end if
            if (parse_status /= 0) then
                write (selection_error, '(A,I0,A,A,A,I0,A)') "Block ", &
                    block_index, " (", trim(adjustl(block_labels(block_index))), &
                    ") requires at least one valid atomic state function index in [1,", max_root, "]."
                if (parse_status == no_levels_selected) selection_error = "Missing level selection. "//trim(selection_error)
                call fail_input_io(input_status, input_unit, selection_error, abort_handler)
            end if
            eigenvector_counts_by_block(block_index) = selected_level_count - previous_selection_count
            highest_selected_level_by_block(block_index) = &
                maxval(requested_level_indices(previous_selection_count + 1:selected_level_count))
            roots = highest_selected_level_by_block(block_index)
            limit = options%subspace_limit(block_csf_count, roots)
            if (eigenvector_counts_by_block(block_index) > roots .or. &
                davidson_workspace_size(block_csf_count, roots, limit) == 0) then
                write(selection_error,'(a,i0,a,i0,a,i0)') "Invalid solver dimensions in block ", block_index, &
                    ", CSFs=", block_csf_count, ", highest root=", roots
                call fail_input_io(0, input_unit, selection_error, abort_handler)
            end if
        end do
        if (check_mixing_offsets) then
            ! The MCP reader keeps a zero sentinel before the physical blocks.
            call block_offsets(csf_counts_by_block(1:symmetry_block_count), eigenvector_counts_by_block, total, invalid_block)
            if (invalid_block < 0) then
                call fail_input_io(0, input_unit, "MCDHF block count mismatch for mixing offsets", abort_handler)
            else if (invalid_block > 0) then
                write(selection_error,'(a,i0)') "MCDHF mixing coefficient offset overflow in block ", invalid_block
                call fail_input_io(0, input_unit, selection_error, abort_handler)
            end if
        end if
    end subroutine read_block_level_selection
end module block_level_selection
