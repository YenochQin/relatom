module rmcdhf_input_summary
    implicit none (type, external)

    ! Module interface
    private
    public :: write_input_summary
contains

    ! Report the basis, nuclear model, radial grid and averaging options to the summary unit.
    subroutine write_input_summary
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit

        use, intrinsic :: iso_fortran_env, only: real64
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: electron_count, nuclear_mass_in_electron_masses, requested_level_indices, &
            ionic_charge, selected_level_count, nuclear_charge
        use scf_iteration_state, only: requested_level_weights
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        use radial_grid_setup, only: write_radial_grid_summary
        use radial_origin_blocks, only: origin_relative_tolerance
        use radial_difference_coefficients, only: scf_origin_last
        use atomic_calculation_state, only: working_tolerance
        use angular_solver_input, only: mcp_first_order_perturbation
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: first_grid_index_beyond_fermi_c
        use orbital_csf_basis, only: csf_count, orbital_count
        use integer_format, only: format_integer
        implicit none (type, external)

        ! Local declarations
        integer :: text_length, record_end, selected_level_index, field_start
        character :: record*256, number_text*4
        ! Derive the ionic charge from the nuclear charge and electron count.
        ionic_charge = nint(nuclear_charge) - electron_count
        ! Report the electron, orbital, and CSF counts.
        write (summary_output_unit, *)
        call format_integer (electron_count, record, text_length)
        write (summary_output_unit, *) "There are "//record(1:text_length)//" electrons in the cloud"
        call format_integer (csf_count, record, text_length)
        write (summary_output_unit, *) " in "//record(1:text_length)//" relativistic configuration state functions"
        call format_integer (orbital_count, record, text_length)
        write (summary_output_unit, *) " based on "//record(1:text_length)//" relativistic subshells."
        ! Report the first-order cutoff when the calculation restricts CSF interactions.
        if (mcp_first_order_perturbation()) then
            write (summary_output_unit, *)
            call format_integer (first_order_csf_cutoff, record, text_length)
            write (summary_output_unit, *) " Configuration state functions 1--"//record(1:text_length)//" constitute"//&
                " the zero-order space;"
        end if
        ! Report the nuclear model and isotope parameters.
        write (summary_output_unit, *)
        write (summary_output_unit, '("The atomic number is ",1f14.10,";")') nuclear_charge

        if (nuclear_mass_in_electron_masses == 0.0_real64) then
            write (summary_output_unit, *) " the nucleus is stationary;"
        else
            write (summary_output_unit, '(" the mass of the nucleus is ",es20.12e3," electron masses;")') &
                nuclear_mass_in_electron_masses
        end if
        if (nuclear_model_parameter_count == 2) then
            write (summary_output_unit, *) " Fermi nucleus:"
            write (summary_output_unit, '(A,ES20.12E3,A)') &
                "  Half-density radius (nuclear_model_parameters(1)) = ", nuclear_model_parameters(1), " Bohr radii", &
                "  Diffuseness (nuclear_model_parameters(2)) = ", nuclear_model_parameters(2), " Bohr radii"
            call format_integer (first_grid_index_beyond_fermi_c, record, text_length)
            write (summary_output_unit, *) " there are "//record(1:text_length)//&
                " tabulation points in the nucleus."
        else
            write (summary_output_unit, *) " point nucleus."
        end if
        ! Report the enabled Hamiltonian corrections.
        write (summary_output_unit, *)
        write (summary_output_unit, '("Speed of light = ",es20.12e3," atomic units.")') relativity%speed_of_light_au
        ! Report the radial grid parameters.
        write (summary_output_unit, *)
        call write_radial_grid_summary(summary_output_unit)
        write(summary_output_unit,'(a,i0,2(a,es24.16e3))') "SCF radial DEFCOR=8 start=T",scf_origin_last, &
            " origin_relative=",origin_relative_tolerance," ACCY=",working_tolerance
        write (summary_output_unit, *)
        ! (E)AL calculation, returns here
        if (selected_level_count == 0) then
            write (summary_output_unit, *) "(E)AL calculation. Average-level or extended average-level optimization."
            return
        end if
        ! Info exclusively for EOL calculations
        if (selected_level_count == 1) then
            write (summary_output_unit, *) "OL calculation. Optimal-level orbital optimization."
            call format_integer (requested_level_indices(1), record, text_length)
            write (summary_output_unit, *) "Level "//record(1:text_length)//" will be optimised."
        else
            write (summary_output_unit, *) "EOL calculation. Extended optimal-level orbital optimization."
            call format_integer (selected_level_count, record, text_length)
            write (summary_output_unit, *) record(1:text_length)//" levels will be optimised;"
            record(1:20) = " their indices are: "
            record_end = 20
            do selected_level_index = 1, selected_level_count
                field_start = record_end + 1
                call format_integer (requested_level_indices(selected_level_index), number_text, text_length)
                if (selected_level_index /= selected_level_count) then
                    record_end = field_start + text_length + 1
                    record(field_start:record_end) = number_text(1:text_length)//", "
                else
                    record_end = field_start + text_length
                    record(field_start:record_end) = number_text(1:text_length)//"."
                end if
                if (record_end < 120) cycle
                write (summary_output_unit, *) record(1:record_end)
                record(1:2) = "  "
                record_end = 2
            end do
            if (record_end /= 2) write (summary_output_unit, *) record(1:record_end)
            if (requested_level_weights(1) == (-1.0_real64)) then
                write (summary_output_unit, *) "Each is assigned its statistical weight;"
            else if (requested_level_weights(1) == (-2.0_real64)) then
                write (summary_output_unit, *) "All levels are weighted equally;"
            else
                write (summary_output_unit, *) " weighted as follows:"
                write (summary_output_unit, '(*(1x,es24.16e3))') &
                    (requested_level_weights(selected_level_index), selected_level_index=1,selected_level_count)
            end if
        end if

        return
    end subroutine write_input_summary
end module rmcdhf_input_summary
