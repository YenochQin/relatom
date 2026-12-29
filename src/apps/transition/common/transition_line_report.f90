module transition_line_report
    use binary_stream_writer, only: stream_writer
    use transition_coordination, only: checkpoint, agree_transition
    use, intrinsic :: iso_fortran_env, only: real64
    use radiative_line_strengths, only: radiative_line, gauge_strengths
    implicit none (type, external)
    private
    public :: begin_transition_report, check_transition_csv
    public :: open_transition_csv, close_transition_csv, write_transition_line

    type(stream_writer) :: csv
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
        use transition_multipoles, only: requests
        type(terminal_report), intent(inout) :: report
        type(biorthogonal_pair), intent(in) :: pair
        character(*), intent(in) :: names(2)
        integer :: i
        character(48) :: label

        call report_pair_inputs(report, pair, names, include_transformed=.true.)
        do i = 1, size(requests)
            label = requests(i)%name
            if (requests(i)%different_j) label = trim(label)//" (different J only)"
            call report%field("Multipole", label)
        end do
        call report%stage(stage_transition)
    end subroutine

    subroutine open_transition_csv(name, from_ci, signed_elements, path, directory)
        use calculation_state_files, only: transition_csv_path
        character(*), intent(in) :: name(2)
        logical, intent(in) :: from_ci, signed_elements
        character(*), intent(in), optional :: directory
        character(:), allocatable, intent(out) :: path

        path = transition_csv_path(name(1),name(2),from_ci,signed_elements,directory)
        call csv%open_staged(path,capacity=16384)
        call csv%append(csv_header)
        if (signed_elements) call csv%append(phase_columns)
        call csv%append(new_line("a"))
    end subroutine open_transition_csv

    ! Every rank votes, including workers without a CSV writer.
    subroutine check_transition_csv(agree, status, context)
        procedure(agree_transition), optional :: agree
        integer, optional, intent(in) :: status
        character(*), optional, intent(in) :: context
        if (present(status)) then
            if (status /= 0) call csv%fail("Close transition input",context,status)
        end if
        call checkpoint("Transition I/O",csv,agree)
    end subroutine check_transition_csv

    subroutine close_transition_csv(root, agree)
        logical, intent(in) :: root
        procedure(agree_transition), optional :: agree

        if (root) call csv%seal()
        call checkpoint("Seal transition CSV",csv,agree)
        if (root) call csv%publish()
        call checkpoint("Publish transition CSV",csv,agree)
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
        character(512) :: record_message, record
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
        write(record, decimal="point", fmt='(2(a,",",i0,2(",",a),","),a,",",3a,",",a,",",a)', &
            iostat=record_status, iomsg=record_message) &
            trim(file_label(upper)), level(upper), trim(adjustl(upper_j)), trim(adjustl(parity_labels(parity(upper)))), &
            trim(file_label(lower)), level(lower), trim(adjustl(lower_j)), trim(adjustl(parity_labels(parity(lower)))), &
            csv_number(line%wavenumber), trim(coulomb_csv), trim(b_csv), trim(multipole), &
            csv_number(line%vacuum_wavelength), trim(phase_csv)
        if (record_status /= 0) then
            call csv%fail("Format transition CSV",record_message,record_status)
            return
        end if
        call csv%append(trim(record)//new_line("a"))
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
