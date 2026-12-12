! Run the shared serial radiative transition workflow for the standard and signed-element CSV reports.
module transition_serial_driver
    implicit none (type, external)
    private
    public :: run_serial_transition
contains
    subroutine run_serial_transition(signed_elements)
        ! Module dependencies
        use terminal_output, only: startup_rule
        use, intrinsic :: iso_fortran_env, only: int64, output_unit
        use nucleus_data_format, only: nucleus_data_filename
        use calculation_input_defaults, only: input_mixing_file_kind, nondefault_options_flag, angular_output_dump_flag
        use debug_output_settings, only: rmcdhf_debug_flags
        use yes_no_input, only: read_yes_no
        use machine_constants, only: initialize_machine_constants
        use physical_constants, only: initialize_physical_constants

        ! Procedure interfaces
        use calculation_state_files, only: state_name_length, read_state_pair
        use merge_transition_csf_bases_interface, only: merge_transition_csf_bases

        use read_transition_options_interface, only: read_transition_options

        ! Module dependencies
        use log_factorial_table, only: initialize_log_factorial_table

        ! Procedure interfaces
        use transition_strengths, only: calculate_oscillator_strengths
        use radial_wavefunctions, only: initial_radial_orbitals, final_radial_orbitals

        ! Module dependencies
        use program_banners, only: transition_banner, transition_startup, transition_phase_startup
        use run_timer, only: begin_run_timer, finish_run_timer, write_run_stage
        use biorthogonal_state_files, only: report_pair_inputs, biorthogonal_pair, files_for_biorthogonal_pair, &
            validate_biorthogonal_input, release_biorthogonal_lock
        use transition_basis_blocks, only: transition_csf_basis_ids
        implicit none (type, external)

        ! Arguments
        logical, intent(in) :: signed_elements

        ! Local declarations
        integer(int64) :: start_clock_count
        logical :: yes
        character(state_name_length+1) :: name(2)
        character(len(nucleus_data_filename)) :: nucleus_file_path

        type(biorthogonal_pair) :: pair

        call begin_run_timer (start_clock_count, "RTRANSITION", banner=transition_banner, &
            defer_rule=.true., startup=merge(transition_phase_startup, transition_startup, signed_elements))
        nucleus_file_path = nucleus_data_filename
        if (signed_elements) then
            write(output_unit,*) "Output file: name1.name2.{mcdhf,ci}.transition.phase.csv"
        else
            write(output_unit,*) "Output file: name1.name2.{mcdhf,ci}.transition.csv"
        end if
        write(output_unit,*) "Angular files: <length>.name1.name2.rtransition.<multipole>.angular.cache"
        write (output_unit, "(a)") startup_rule

        yes = read_yes_no("Default settings? (y/n)")
        if (yes) then
            nondefault_options_flag = 0
            angular_output_dump_flag = 1
        else
            nondefault_options_flag = 1
            yes = read_yes_no("Dump angular data to file? (y/n)")
            if (yes) then
                angular_output_dump_flag = 1
            else
                angular_output_dump_flag = 0
            end if
        end if
        yes = read_yes_no("Read mixing coefficients from a configuration interaction calculation? (y/n)")
        if (yes) then
            input_mixing_file_kind = 0
        else
            input_mixing_file_kind = 1
        end if
        rmcdhf_debug_flags = .false.
        call initialize_machine_constants
        call initialize_physical_constants
        call read_state_pair(name(1), name(2))
        ! Load both descriptors and retain their identities for the ordered-pair manifest.
        call merge_transition_csf_bases (name)
        ! Use originals for a same-state transition and keep a read lock on cross-state inputs until reporting ends.
        pair = files_for_biorthogonal_pair(name, input_mixing_file_kind == 0, ".")
        call report_pair_inputs(pair, name, include_transformed=.true.)
        call validate_biorthogonal_input(pair, name, transition_csf_basis_ids)
        call read_transition_options (nucleus_file_path, pair%transition_files)
        ! Initialize the log-factorial table for angular algebra.
        call initialize_log_factorial_table
        call write_run_stage("Transition")
        call calculate_oscillator_strengths(name, pair%transition_files, signed_elements)
        deallocate(initial_radial_orbitals, final_radial_orbitals)

        call release_biorthogonal_lock(pair)
        call finish_run_timer (start_clock_count)
    end subroutine run_serial_transition
end module transition_serial_driver
