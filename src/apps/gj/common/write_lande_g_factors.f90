! Write the electronic Landé factor, its correction, and their sum for each selected level.
module write_lande_g_factors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_lande_g_factors
contains

    subroutine write_lande_g_factors(state_name, mixing_file_kind, diagonal_magnetic_elements, &
            diagonal_anomalous_elements, report)
        ! Module dependencies
        use run_report, only: terminal_report
        use input_error_handling, only: open_required_file, close_output
        use, intrinsic :: iso_fortran_env, only: real64
        use lande_factors, only: calculate_lande_g_factor
        use angular_symmetry_labels,         only: format_j_label, parity_labels
        use isotope_properties,        only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
        use selected_level_indices,          only: active_level_count, active_level_indices
        use level_symmetry_metadata,          only: level_two_j_plus_one, level_parity_signs
        implicit none (type, external)

        ! Arguments and local declarations
        type(terminal_report), intent(inout) :: report
        integer :: lande_output_unit
        character(*), intent(in) :: state_name
        integer, intent(in) :: mixing_file_kind
        real(real64), intent(in) :: diagonal_magnetic_elements(active_level_count), &
                & diagonal_anomalous_elements(active_level_count)
        integer :: level_index, two_j_plus_one, state_name_first_blank
        real(real64) :: lande_g, lande_g_correction, total_g
        character(:), allocatable :: report_path

        state_name_first_blank = index(state_name," ")
        if (mixing_file_kind == 0) then
            report_path = state_name(1:state_name_first_blank-1)//".cigj"
        else
            report_path = state_name(1:state_name_first_blank-1)//".gj"
        end if
        call open_required_file(lande_output_unit, report_path, &
            action="write", status="unknown", position="rewind")
        write (lande_output_unit, '("Nuclear spin                        ",es23.15e3," au")') nuclear_spin
        write (lande_output_unit, '("Nuclear magnetic dipole moment      ",es23.15e3," n.m.")') nuclear_magnetic_dipole_moment
        write (lande_output_unit, '("Nuclear electric quadrupole moment  ",es23.15e3," barns")') nuclear_electric_quadrupole_moment
        write (lande_output_unit, &
            & '(/,/," Interaction constants:"/,/," Level1  J Parity ",10x,"g_J",14x,"delta g_J",11x,"total g_J"/&
            &)')
        do level_index = 1, active_level_count
            two_j_plus_one = level_two_j_plus_one(level_index)
            if (two_j_plus_one <= 1) cycle
            call calculate_lande_g_factor(two_j_plus_one, diagonal_magnetic_elements(level_index), &
                diagonal_anomalous_elements(level_index), lande_g, lande_g_correction, total_g)
            write (lande_output_unit, '(1x,1i3,5x,2a,3es20.10e3)') active_level_indices(level_index), &
                & format_j_label(two_j_plus_one), &
                & parity_labels((level_parity_signs(level_index)+3)/2), lande_g, lande_g_correction, &
                total_g
        end do
        call close_output(lande_output_unit, report_path)
        call report%output("Landé g factors", report_path)
        return
    end subroutine write_lande_g_factors
end module write_lande_g_factors_interface
