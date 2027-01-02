module write_input_summary_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_input_summary
contains

    ! Write the calculation settings to the CI summary.
    subroutine write_input_summary
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
        use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, include_specific_mass_shift, &
            include_transverse_interaction, include_vacuum_polarization
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: electron_count, nuclear_mass_in_electron_masses, nuclear_charge, selected_level_count, &
            requested_level_indices
        use radial_grid_setup, only: write_radial_grid_summary
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state, only: first_grid_index_beyond_fermi_c
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_energy_parameters, orbital_origin_exponents, &
            orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: current_radial_orbitals
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use rci_csf_cutoffs, only: csf_cutoff_by_block
        use integer_format_with_context, only: format_integer_with_context
        implicit none (type, external)

        ! Local declarations
        integer   :: formatted_length, symmetry_block_index, first_order_csf_cutoff, orbital_index, last_written_column, &
            & next_output_column
        integer :: selected_level_index
        character(len=256) :: summary_line
        character(len=range(selected_level_count)+2) :: formatted_level_index

        ! Write a timestamp in the summary header.
        !
        ! Report the electron, orbital, and CSF counts.
        write (summary_output_unit, *)
        call format_integer_with_context (electron_count, summary_line, formatted_length, "write_input_summary: electron_count")
        write (summary_output_unit, *) "There are "//summary_line(1:formatted_length)//" electrons in the cloud"
        call format_integer_with_context (csf_count, summary_line, formatted_length, "write_input_summary: csf_count")
        write (summary_output_unit, *) " in "//summary_line(1:formatted_length)//" relativistic configuration state functions"
        call format_integer_with_context (orbital_count, summary_line, formatted_length, "write_input_summary: orbital_count")
        write (summary_output_unit, *) " based on "//summary_line(1:formatted_length)//" relativistic subshells."
        ! Report the first-order cutoff when the calculation restricts CSF interactions.
        if (use_first_order_csf_perturbation) then
            write (summary_output_unit, *)
            do symmetry_block_index = 1, symmetry_block_count
                first_order_csf_cutoff = csf_cutoff_by_block(symmetry_block_index)
                call format_integer_with_context (first_order_csf_cutoff, summary_line, formatted_length, &
                    & "write_input_summary: first_order_csf_cutoff")
                write (summary_output_unit, *) " Configuration state functions 1--"//summary_line(1:formatted_length)// &
                    " constitute"// &
                    " the zero-order space. symmetry_block_index = ", symmetry_block_index, &
                    " csf_counts_by_block = ", csf_counts_by_block(symmetry_block_index)
            end do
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
            call format_integer_with_context (first_grid_index_beyond_fermi_c, summary_line, formatted_length, &
                "write_input_summary: first_grid_index_beyond_fermi_c")
            write (summary_output_unit, *) " there are "//summary_line(1:formatted_length)//&
                " tabulation points in the nucleus."
        else
            write (summary_output_unit, *) " point nucleus."
        end if
        ! Report the enabled Hamiltonian corrections.
        write (summary_output_unit, *)
        write (summary_output_unit, '("Speed of light = ",es20.12e3," atomic units.")') relativity%speed_of_light_au
        write (summary_output_unit, *)
        if (include_transverse_interaction .or. include_vacuum_polarization .or. include_normal_mass_shift .or. &
            include_specific_mass_shift) then
            write (summary_output_unit, *) "Corrections added to the Dirac-Coulomb Hamiltonian:"
            if (include_transverse_interaction) write (summary_output_unit, '("  Transverse interaction, scale factor for the", &
                & " photon frequency: ",es16.8e3,&
                &";")') transverse_photon_frequency_scale
            if (include_vacuum_polarization) write (summary_output_unit, *) " Vacuum polarization"
            if (include_normal_mass_shift) write (summary_output_unit, *) " Normal mass shift"
            if (include_specific_mass_shift) write (summary_output_unit, *) " Specific mass shift"
            write (summary_output_unit, *) " The resulting Hamiltonian will be diagonalized."
        else
            write (summary_output_unit, *) "Only the Dirac-Coulomb Hamiltonian will be diagonalized."
        end if
        if (estimate_self_energy) then
            write (summary_output_unit, *) &
                "Diagonal self-energy contributions will be estimated"
            write (summary_output_unit, *) " from a screened hydrogenic approximation."
        end if
        ! Report the radial grid parameters.
        write (summary_output_unit, *)
        call write_radial_grid_summary(summary_output_unit)
        ! Write out the orbital properties
        write (summary_output_unit, *)
        write (summary_output_unit, *) "Subshell radial wavefunction summary:"
        write (summary_output_unit, *)
        write (summary_output_unit, '(a8,1x,a24,1x,a17,1x,a24,1x,a19,1x,a19,1x,a15)') &
            "Subshell", "Binding energy (hartree)", "origin_parameters", "orbital_origin_exponents", &
            "large_components(2)", "small_components(2)", "last_grid_index"
        do orbital_index = 1, orbital_count
            write (summary_output_unit, '(4x,i2,a2,1x,es24.10e3,1x,es17.3e3,1x,f24.2,1x,2(es19.3e3,1x),i15)') &
                orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                    & orbital_energy_parameters(orbital_index), &
                & current_radial_orbitals%origin_parameters(orbital_index), orbital_origin_exponents(orbital_index), &
                    & current_radial_orbitals%large_components(2,orbital_index), &
                & current_radial_orbitals%small_components(2,orbital_index), &
                current_radial_orbitals%last_grid_index(orbital_index)
        end do
        ! Report the input selection for all blocks before block diagonalization begins.
        write (summary_output_unit, *)
        if (selected_level_count == 1) then
            write (summary_output_unit, '(1x,"Level ",i0," will be computed.")') requested_level_indices(1)
        else
            write (summary_output_unit, '(1x,i0," levels will be computed;")') selected_level_count
            summary_line(1:20) = " their indices are: "
            last_written_column = 20
            do selected_level_index = 1, selected_level_count
                next_output_column = last_written_column + 1
                call format_integer_with_context (requested_level_indices(selected_level_index), formatted_level_index, &
                    formatted_length, "write_input_summary: requested_level_indices(i)")
                if (selected_level_index /= selected_level_count) then
                    last_written_column = next_output_column + formatted_length + 1
                    summary_line(next_output_column:last_written_column) = formatted_level_index(1:formatted_length)//", "
                else
                    last_written_column = next_output_column + formatted_length
                    summary_line(next_output_column:last_written_column) = formatted_level_index(1:formatted_length)//"."
                end if
                if (last_written_column < 120) cycle
                write (summary_output_unit, *) summary_line(1:last_written_column)
                summary_line(1:2) = "  "
                last_written_column = 2
            end do
            if (last_written_column /= 2) write (summary_output_unit, *) summary_line(1:last_written_column)
        end if
    end subroutine write_input_summary
end module write_input_summary_interface
