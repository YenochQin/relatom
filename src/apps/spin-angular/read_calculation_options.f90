! Read the settings that select CSF interactions for angular-coefficient generation.
module read_calculation_options_interface
    use input_error_handling, only: flush_answer_prompt
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    subroutine read_calculation_options
        ! Module dependencies
        use calculation_file_units, only: angular_log_unit
        use csf_block_cutoffs, only: active_csf_cutoffs
        use calculation_input_defaults, only: nondefault_options_flag
        use, intrinsic :: iso_fortran_env, only: output_unit
        use mcp_generation_options, only: diagonal_only, use_first_order_restriction
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use yes_no_input, only: read_yes_no
        implicit none (type, external)

        ! Local declarations
        integer :: symmetry_block_index

        active_csf_cutoffs = 0
        diagonal_only = .false.
        if (diagonal_only) then
            use_first_order_restriction = .false.
            do symmetry_block_index = 1,100
                active_csf_cutoffs(symmetry_block_index) = 0
            end do
        else
            if (nondefault_options_flag /= 0) then

                use_first_order_restriction = .true.
            else
                use_first_order_restriction = .false.
            end if
            ! The first ICCUT CSFs in each block remain in the variational space.
            if (use_first_order_restriction) then
                write (output_unit,*) "For each block, enter the number of configuration state functions to treat variationally."
                write (output_unit,*) "The remaining functions are treated by first-order perturbation theory."
                do symmetry_block_index = 1,symmetry_block_count
                    write(output_unit,*) "Enter active_csf_cutoffs for block ",symmetry_block_index
                    call flush_answer_prompt()
                    read *, active_csf_cutoffs(symmetry_block_index)
                    write (output_unit, "(a)") ""
                    write(angular_log_unit,*) active_csf_cutoffs(symmetry_block_index), &
                        "! active_csf_cutoffs for block ", symmetry_block_index

                end do
            end if
        end if

        return
    end subroutine read_calculation_options
end module read_calculation_options_interface
