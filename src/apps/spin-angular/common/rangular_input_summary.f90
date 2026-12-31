module rangular_input_summary
    implicit none (type, external)

    ! Module interface
    private
    public :: write_input_summary, report_angular_input, report_angular_block
contains

    subroutine report_angular_input(report,reuse)
        use application_config, only: record_config, cfg_flag
        use run_report, only: terminal_report, stage_configurations, stage_spin_angular
        type(terminal_report), intent(inout) :: report
        logical, optional, intent(in) :: reuse

        if (present(reuse).and..not.cfg_flag("zero_first")) call record_config("reuse",reuse)
        call report%stage(stage_configurations)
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
        use mcp_generation_options, only: use_first_order_restriction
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
        if (use_first_order_restriction) then
            do symmetry_block_index = 1, symmetry_block_count
                write (summary_output_unit, *)
                call format_integer (active_csf_cutoffs(symmetry_block_index), record, text_length)
                write (summary_output_unit, *) "Configuration state functions 1--"//record(1:text_length)//" constitute"//&
                    " the zero-order space."
            end do
        end if
        return
    end subroutine write_input_summary
end module rangular_input_summary
