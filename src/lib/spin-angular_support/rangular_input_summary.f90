module rangular_input_summary
    implicit none (type, external)

    ! Module interface
    private
    public :: write_input_summary, report_angular_input, report_angular_block
contains

    subroutine report_angular_input(report, state, descriptors, header, reuse)
        use run_report, only: terminal_report, stage_input, stage_spin_angular
        use csf_descriptor_reader, only: descriptor_header_path
        use mcp_generation_options, only: use_first_order_restriction
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: state, descriptors, header
        logical, optional, intent(in) :: reuse

        call report%stage(stage_input)
        call report%field("State", state)
        call report%field("CSF file", descriptors)
        call report%field("CSF header", descriptor_header_path(descriptors, header))
        call report%field("Interaction", merge("Zero-first", "Full      ", use_first_order_restriction))
        if (present(reuse)) call report%field("Reuse previous", merge("Yes", "No ", reuse))
        call report%stage(stage_spin_angular)
    end subroutine

    subroutine report_angular_block(block, symmetry, count)
        use iso_fortran_env, only: output_unit
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: use_first_order_restriction
        integer, intent(in) :: block, count
        character(*), intent(in) :: symmetry

        write(output_unit, "(/,a,i0,a,i0,2a)") "Block = ", block, " , csf_count = ", count, &
            " , J/parity = ", trim(adjustl(symmetry))
        if (use_first_order_restriction) write(output_unit, "(a,i0)") "  Variational CSFs  ", active_csf_cutoffs(block)
        write(output_unit, "(a)") ""
    end subroutine

    subroutine write_input_summary
        ! Module dependencies
        use calculation_file_units, only: ensure_summary_output, summary_output_unit

        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use atomic_calculation_state, only: electron_count
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: diagonal_only, use_first_order_restriction
        use orbital_csf_basis, only: csf_count, orbital_count
        use integer_format, only: format_integer
        implicit none (type, external)

        ! Local declarations
        integer :: text_length, symmetry_block_index
        character :: time_text*10, date_text*8
        character :: record*256
        ! Write a timestamp in the summary header.
        call date_and_time(date=date_text, time=time_text)
        call ensure_summary_output()
        write (summary_output_unit, *) "Spin-angular coefficient calculation at ", time_text, " on ", date_text, "."
        ! Report the electron, orbital, and CSF counts.
        write (summary_output_unit, *)
        call format_integer (electron_count, record, text_length)
        write (summary_output_unit, *) "There are "//record(1:text_length)//" electrons in the cloud"
        call format_integer (csf_count, record, text_length)
        write (summary_output_unit, *) " in "//record(1:text_length)//" relativistic configuration state functions"
        call format_integer (orbital_count, record, text_length)
        write (summary_output_unit, *) " based on "//record(1:text_length)//" relativistic subshells."
        ! Report the first-order cutoff when the calculation restricts CSF interactions.
        if (diagonal_only) then
            write (summary_output_unit, *)
            write (summary_output_unit, *) "Only diagonal matrix elements are computed."
        else
            if (use_first_order_restriction) then
                do symmetry_block_index = 1, symmetry_block_count
                    write (summary_output_unit, *)
                    call format_integer (active_csf_cutoffs(symmetry_block_index), record, text_length)
                    write (summary_output_unit, *) "Configuration state functions 1--"//record(1:text_length)//" constitute"//&
                        " the zero-order space."
                end do
            end if
        end if
        return
    end subroutine write_input_summary
end module rangular_input_summary
