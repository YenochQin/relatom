! Close the calculation summary after writing the final records.
module finish_summary_interface
    use input_error_handling, only: close_output
    implicit none (type, external)

    ! Module interface
    private
    public :: finish_summary
contains

    ! Append orbital properties, radial moments and any selected-level results before closing the summary unit.
    subroutine finish_summary
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: requested_level_indices, selected_level_count
        use eigenstate_expansions, only: shifted_eigenvalues
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use scf_iteration_state, only: orbital_occupation_weights, orbital_self_consistency_errors
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap

        ! Procedure interfaces
        use write_scf_energies_interface, only: write_scf_energies
        use write_csf_weights_interface, only: write_csf_weights
        implicit none (type, external)

        ! Local declarations
        integer :: orbital_index, mode
        real(real64) :: inverse_radius_moment, radius_moment, radius_squared_moment, radius_fourth_moment, &
            inverse_cubic_radius_moment
        ! Write out the orbital properties
        write (summary_output_unit, '(/,A,/)') "Radial wavefunction summary:"
        write (summary_output_unit, '(a8,1x,a24,1x,a17,1x,a24,1x,a19,1x,a19,1x,a22,1x,a15)') &
            "Subshell", "Binding energy (hartree)", "origin_parameters", "orbital_origin_exponents", &
            "large_components(2)", "small_components(2)", "Self-consistency error", "last_grid_index"
        do orbital_index = 1, orbital_count
            write (summary_output_unit, '(4x,i2,a2,1x,es24.10e3,1x,es17.3e3,1x,f24.2,1x,2(es19.3e3,1x),es22.3e3,1x,i15)') &
                orbital_principal_n(orbital_index),orbital_symmetry_labels(orbital_index),orbital_energy_parameters( &
                & orbital_index), &
                & orbitals%origin_parameters(orbital_index),orbital_origin_exponents(orbital_index),orbitals%large_components(2, &
                & orbital_index),orbitals%small_components(2,orbital_index), &
                orbital_self_consistency_errors(orbital_index), orbitals%last_grid_index(orbital_index)
        end do
        write (summary_output_unit, '(/18x,"-3",14x,"-1",29x,"2",14x,"4",5x,"Generalised"/"Subshell",4x,"<  r  >",8x,"<  r  >",8x,&
            &"<  r  >",8x,"<  r  >",8x,"<  r  >",6x,"occupation"/)')
        do orbital_index = 1, orbital_count
            inverse_radius_moment = integrate_weighted_radial_overlap(orbital_index,orbital_index,-1)
            radius_moment = integrate_weighted_radial_overlap(orbital_index,orbital_index,1)
            radius_squared_moment = integrate_weighted_radial_overlap(orbital_index,orbital_index,2)
            radius_fourth_moment = integrate_weighted_radial_overlap (orbital_index,orbital_index, 4)
            inverse_cubic_radius_moment = 0.0_real64
            if (orbital_symmetry_labels(orbital_index) /= "s " .and. orbital_symmetry_labels(orbital_index) /= "p-") then
                inverse_cubic_radius_moment = integrate_weighted_radial_overlap(orbital_index,orbital_index,-3)
            end if
            write (summary_output_unit,'(1x,1i2,1a2,1x,6es15.5e3)') &
                orbital_principal_n(orbital_index),orbital_symmetry_labels(orbital_index),inverse_cubic_radius_moment, &
                    inverse_radius_moment,radius_moment,radius_squared_moment,radius_fourth_moment, &
                    orbital_occupation_weights(orbital_index)
        end do
        if (selected_level_count /= 0) then
            mode = 0
            call write_scf_energies (shifted_eigenvalues,requested_level_indices,selected_level_count,mode)
            call write_csf_weights (.false.)
        end if
        call close_output(summary_output_unit, "SCF summary")
        return
        return
    end subroutine finish_summary
end module finish_summary_interface
