module transition_line_report
    use input_error_handling, only: fail_file_io, close_output
    use, intrinsic :: iso_fortran_env, only: real64
    use radiative_line_strengths, only: radiative_line, gauge_strengths
    implicit none (type, external)
    private
    public :: begin_transition_report
    public :: open_transition_csv, close_transition_csv, write_transition_line

    integer :: csv_output_unit
    ! Match the column order of RelAtom Kit TransitionLoader's standard report table.
    character(*), parameter :: csv_header = &
        'upper_file,upper_pos,upper_j,upper_parity,lower_file,lower_pos,lower_j,lower_parity,energy,' // &
        'transition_rate_C,gf_C,line_strength_C,transition_rate_B,gf_B,line_strength_B,transition_type,' // &
        'wavelength_vacuum_angstrom,wavelength_air_angstrom'
    character(*), parameter :: phase_columns = ',matrix_element_C,matrix_element_B'
contains
    subroutine begin_transition_report(report, pair, names)
        use biorthogonal_state_files, only: biorthogonal_pair, report_pair_inputs
        use run_report, only: terminal_report, stage_transition
        use transition_matrix_workspace, only: requested_multipole_codes, requested_multipole_count
        use transition_off_diagonal_flags, only: different_j_only
        type(terminal_report), intent(inout) :: report
        type(biorthogonal_pair), intent(in) :: pair
        character(*), intent(in) :: names(2)
        integer :: i, code
        character(48) :: label

        call report_pair_inputs(report, pair, names, include_transformed=.true.)
        do i = 1, requested_multipole_count
            code = requested_multipole_codes(i)
            write(label, "(a,i0)") merge("E", "M", sign(1,code) == (-1)**abs(code)), abs(code)
            if (different_j_only(code)) label = trim(label)//" (different J only)"
            call report%field("Multipole", label)
        end do
        call report%stage(stage_transition)
    end subroutine

    subroutine open_transition_csv(name, from_ci, signed_elements, path, directory)
        use calculation_state_files, only: transition_csv_path
        character(*), intent(in) :: name(2)
        logical, intent(in) :: from_ci, signed_elements
        character(*), intent(in), optional :: directory
        integer :: record_status
        character(512) :: record_message
        character(:), allocatable, intent(out) :: path

        path = transition_csv_path(name(1), name(2), from_ci, signed_elements, directory)
        block
            integer :: file_status
            character(512) :: file_message
            open(newunit=csv_output_unit, file=path, status='replace', action='write', decimal='point', &
                iostat=file_status, iomsg=file_message)
            if (file_status /= 0) call fail_file_io("Opening "//path, file_status, file_message)
        end block
        write(csv_output_unit, fmt='(2a)', &
            iostat=record_status, iomsg=record_message) csv_header, trim(merge(phase_columns, &
                repeat(' ', len(phase_columns)), signed_elements))
        if (record_status /= 0) &
            call fail_file_io("Writing transition CSV", record_status, record_message)
    end subroutine open_transition_csv

    subroutine close_transition_csv()
        call close_output(csv_output_unit, "transition CSV")
    end subroutine close_transition_csv

    subroutine write_transition_line(line, initial_level_index, final_level_index, same_state, signed_elements)
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use level_symmetry_metadata, only: initial_level_two_j_plus_one, final_level_two_j_plus_one, &
            initial_level_parity_signs, final_level_parity_signs
        use selected_level_indices, only: initial_level_indices, final_level_indices
        use transition_matrix_workspace, only: transition_multipole_rank
        type(radiative_line), intent(in) :: line
        integer, intent(in) :: initial_level_index, final_level_index
        logical, intent(in) :: same_state, signed_elements
        integer :: record_status
        character(512) :: record_message
        integer :: upper, lower, level(2), weight(2), parity(2)
        character(2) :: file_label(2)
        character(:), allocatable :: upper_j, lower_j
        character(3) :: multipole
        character(78) :: coulomb_csv, b_csv
        character(50) :: phase_csv

        if (.not. line%passes_cutoff) return
        level = [initial_level_indices(initial_level_index), final_level_indices(final_level_index)]
        weight = [initial_level_two_j_plus_one(initial_level_index), final_level_two_j_plus_one(final_level_index)]
        parity = ([initial_level_parity_signs(initial_level_index), final_level_parity_signs(final_level_index)] + 3)/2
        file_label = ['f1', 'f2']
        if (same_state) file_label = 'f '
        ! Put levels in emission order while retaining their original state-file labels.
        upper = merge(1, 2, line%initial_upper)
        lower = 3 - upper
        upper_j = format_j_label(weight(upper))
        lower_j = format_j_label(weight(lower))
        phase_csv = ''
        if (line%electric) then
            coulomb_csv = csv_strength_columns(line%primary)
            b_csv = csv_strength_columns(line%babushkin)
            if (signed_elements) phase_csv = ","//csv_number(signed_element(line%primary))//","// &
                csv_number(signed_element(line%babushkin))
        else
            ! Magnetic lines use the B columns and are identified by transition_type.
            coulomb_csv = ',,,'
            b_csv = csv_strength_columns(line%primary)
            if (signed_elements) phase_csv = ",,"//csv_number(signed_element(line%primary))
        end if
        write(multipole, '(a,i0)') merge('E', 'M', line%electric), transition_multipole_rank
        ! Leave the air wavelength empty, as in RelAtom Kit's standard report table.
        write(csv_output_unit, fmt='(2(a,",",i0,2(",",a),","),a,",",3a,",",a,",",a)', &
            iostat=record_status, iomsg=record_message) &
            trim(file_label(upper)), level(upper), trim(adjustl(upper_j)), trim(adjustl(parity_labels(parity(upper)))), &
            trim(file_label(lower)), level(lower), trim(adjustl(lower_j)), trim(adjustl(parity_labels(parity(lower)))), &
            csv_number(line%wavenumber), trim(coulomb_csv), trim(b_csv), trim(multipole), &
            csv_number(line%vacuum_wavelength), trim(phase_csv)
        if (record_status /= 0) &
            call fail_file_io("Writing transition CSV", record_status, record_message)
    end subroutine write_transition_line

    pure real(real64) function signed_element(gauge) result(element)
        type(gauge_strengths), intent(in) :: gauge

        ! Restore the sign lost when the amplitude was squared.
        element = sqrt(gauge%strength)
        if (gauge%amplitude < 0.0_real64) element = -element
    end function signed_element

    ! A minimal-width ES0 edit can drop the exponent letter with ifx.
    ! Reserve room for the sign and all three exponent digits, then trim.
    pure function csv_number(value) result(field)
        real(real64), intent(in) :: value
        character(:), allocatable :: field
        character(24) :: buffer
        write(buffer,'(es24.16e3)') value
        field = trim(adjustl(buffer))
    end function

    pure function csv_strength_columns(gauge) result(fields)
        type(gauge_strengths), intent(in) :: gauge
        character(78) :: fields

        fields = csv_number(gauge%rate)//","//csv_number(gauge%gf)//","//csv_number(gauge%strength)//","
    end function csv_strength_columns
end module transition_line_report
