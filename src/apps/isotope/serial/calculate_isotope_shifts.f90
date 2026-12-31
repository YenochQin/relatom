! Evaluate the electronic factors used to calculate isotope shifts for selected levels.
module calculate_isotope_shifts_interface
    use application_config, only: cfg_flag
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_isotope_shifts
contains

    subroutine calculate_isotope_shifts(state_name, compute_higher_order_field_shift)
        use isotope_fixed_groups, only: release_groups, level_electron_density_profiles => level_density_profiles
        use isotope_fixed_groups, only: start_serial_groups
        use open_isotope_shift_angular_cache_interface, only: one_body_cache_unit, two_body_cache_unit
        use calculation_file_units, only: summary_output_unit
        use csf_progress, only: report_csf_completion
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use grasp_parameters,    only: max_orbitals
        use atomic_calculation_state, only: electron_mass_u, hartree_to_wavenumber_cm, nuclear_charge, &
            speed_of_light_cm_per_s
        use radial_grid_state, only: radial_grid, radial_point_count
        use nuclear_model_parameters_state, only: nuclear_model_parameters, nuclear_model_parameter_count
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use orbital_csf_basis, only: csf_count
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues

        use isotope_matrix_elements, only: isotope_terms, tabulate
        use isotope_sequence, only: contract
        use open_isotope_shift_angular_cache_interface, only: open_isotope_shift_angular_cache

        use input_error_handling, only: fail_input_io

        use fit_electron_density_interface, only: fit_electron_density, density_fit_point_count

        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name
        logical, intent(in) :: compute_higher_order_field_shift

        ! Local declarations

        real(real64), pointer     :: field_shift_factors_by_level(:, :)
        real(real64), pointer     :: contact_density_at_origin(:)
        real(real64), pointer     :: density_fit_residual_per_mille(:)

        type(isotope_terms), allocatable :: terms
        real(real64) :: leading_sms_hz_u, leading_nms_hz_u
        integer :: level_index, cache_status

        allocate(terms)
        terms%state = state_name
        terms%higher = compute_higher_order_field_shift
        if (compute_higher_order_field_shift) terms%points = &
            & density_fit_point_count(radial_grid(:radial_point_count), &
            nuclear_model_parameter_count, nuclear_model_parameters)
        allocate(terms%density(max_orbitals,max_orbitals,terms%points))

        terms%density(:,:,:) = 0.0_real64

        allocate( field_shift_factors_by_level(6,active_level_count),contact_density_at_origin(active_level_count), &
            density_fit_residual_per_mille(active_level_count) &
            & )

        ! Allocate storage for local arrays
        call start_serial_groups(active_level_count,terms%points)

        call tabulate(terms)

        ! Reuse validated caches and honor the requested publication mode.
        call open_isotope_shift_angular_cache(state_name,terms%one_hit,1,cache_status,one_body_cache_unit)
        if (cache_status /= 0) call fail_input_io(cache_status,one_body_cache_unit, &
            & "isotope: one-body angular cache "//trim(state_name))
        call open_isotope_shift_angular_cache(state_name,terms%sms_hit,2,cache_status,two_body_cache_unit)
        if (cache_status /= 0) call fail_input_io(cache_status,two_body_cache_unit, &
            & "isotope: two-body angular cache "//trim(state_name))
        if (cfg_flag("save_angular_cache")) then
            if (.not.terms%one_hit) terms%one_mode = 1
            if (.not.terms%sms_hit) terms%sms_mode = 1
        end if
        call contract(terms)

        call report_csf_completion("Isotope CSF contractions", csf_count)
        ! Printouts

        write (summary_output_unit,"(a24,i3)") "Number of eigenvalues: ",active_level_count
        write(summary_output_unit,*)
        write(summary_output_unit,*)
        write (summary_output_unit,'(" Level  J Parity  Energy")')
        do level_index = 1, active_level_count
            write (summary_output_unit,'(1x,i3,5x,2a,3x,es20.9e3,"  (a.u.)")') active_level_indices(level_index), &
                format_j_label(level_two_j_plus_one(level_index)), &
                & parity_labels((level_parity_signs(level_index)+3)/2), &
                hamiltonian_energy_shift+shifted_eigenvalues(level_index)
        end do
        write (summary_output_unit,'(//" Level  J Parity  Normal mass shift parameter")')
        do level_index = 1,active_level_count
            write(summary_output_unit,'(/,29x,"<K^1>",13x,"<K^2+K^3>",9x,"<K^1+K^2+K^3>")')
            write (summary_output_unit,'(1x,i3,5x,2a,3x,3es20.9e3,"  (a.u.)")') active_level_indices(level_index), &
                format_j_label(level_two_j_plus_one(level_index)), &
                & parity_labels((level_parity_signs(level_index)+3)/2), &
                leading_nms_by_level(level_index),(total_nms_by_level(level_index)-leading_nms_by_level(level_index)), &
                    & total_nms_by_level(level_index)
            leading_nms_hz_u=leading_nms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s
            write (summary_output_unit,'(20x,3es20.9e3,2x,"(GHz u)")') leading_nms_hz_u*(1.0e-9_real64), &
                (total_nms_by_level(level_index)-leading_nms_by_level(level_index))*electron_mass_u*hartree_to_wavenumber_cm* &
                    & speed_of_light_cm_per_s*(1.0e-9_real64), &
                total_nms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s*(1.0e-9_real64)
        end do

        write (summary_output_unit,'(//" Level  J Parity  Specific mass shift parameter")')
        do level_index = 1,active_level_count
            write(summary_output_unit,'(/,29x,"<K^1>",13x,"<K^2+K^3>",9x,"<K^1+K^2+K^3>")')
            write (summary_output_unit,'(1x,i3,5x,2a,3x,3es20.9e3,"  (a.u.)")') active_level_indices(level_index), &
                format_j_label(level_two_j_plus_one(level_index)), &
                & parity_labels((level_parity_signs(level_index)+3)/2), &
                leading_sms_by_level(level_index),total_sms_by_level(level_index)-leading_sms_by_level(level_index), &
                    & total_sms_by_level(level_index)
            leading_sms_hz_u=leading_sms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s
            if (abs(leading_sms_hz_u) <= (10**8)) then
                write (summary_output_unit,'(20x,3es20.9e3,2x,"(MHz u)")') leading_sms_hz_u*(1.0e-6_real64), &
                    (total_sms_by_level(level_index)-leading_sms_by_level(level_index))*electron_mass_u*hartree_to_wavenumber_cm* &
                        & speed_of_light_cm_per_s*(1.0e-6_real64), &
                    total_sms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s*(1.0e-6_real64)
            else
                write (summary_output_unit,'(20x,3es20.9e3,2x,"(GHz u)")') leading_sms_hz_u*(1.0e-9_real64), &
                    (total_sms_by_level(level_index)-leading_sms_by_level(level_index))*electron_mass_u*hartree_to_wavenumber_cm* &
                        & speed_of_light_cm_per_s*(1.0e-9_real64), &
                    total_sms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s*(1.0e-9_real64)
            end if
        end do
        if(compute_higher_order_field_shift) then
            write (summary_output_unit,'(//" Level  J Parity  Electron density in atomic units"//24x,"Dens. (a.u.)")')
            do level_index = 1,active_level_count
                call fit_electron_density(radial_grid,level_electron_density_profiles(level_index,:),nuclear_charge, &
                    & nuclear_model_parameters,terms%points,field_shift_factors_by_level(:,level_index), &
                    & contact_density_at_origin(level_index), &
                    & density_fit_residual_per_mille(level_index))
                write (summary_output_unit,'(1x,i3,5x,2a,3x,es20.9e3)') active_level_indices(level_index), &
                    format_j_label(level_two_j_plus_one(level_index)), &
                    parity_labels((level_parity_signs(level_index)+3)/2),contact_density_at_origin(level_index)
            end do
            write (summary_output_unit, &
                & '(//" Level  J Parity  Field shift electronic factors and average point discrepancy in fit"//&
                &24x,"F0 (GHz/fm^2)",6x," F2 (GHz/fm^4)",6x," F4 (GHz/fm^6)",6x," F6 (GHz/fm^8)",6x,&
                &" Disc. (per mille)")')
            do level_index = 1,active_level_count
                write (summary_output_unit,'(1x,i3,5x,2a,3x,4es20.9e3,f10.4)') active_level_indices(level_index), &
                    format_j_label(level_two_j_plus_one(level_index)), &
                    parity_labels((level_parity_signs(level_index)+3)/2),field_shift_factors_by_level(1,level_index), &
                        & field_shift_factors_by_level(2,level_index), &
                    field_shift_factors_by_level(3,level_index),field_shift_factors_by_level(4,level_index), &
                        & density_fit_residual_per_mille(level_index)
            end do
            write (summary_output_unit,'(//&
                &" Level  J Parity  Field shift electronic factors (corrected for varying density inside nucleus)"//&
                &24x,"F0VED0 (GHz/fm^2)   F0VED1 (GHz/fm^4)")')
            do level_index = 1,active_level_count
                write (summary_output_unit,'(1x,i3,5x,2a,3x,2es20.9e3)') active_level_indices(level_index), &
                    format_j_label(level_two_j_plus_one(level_index)), &
                    parity_labels((level_parity_signs(level_index)+3)/2),field_shift_factors_by_level(5,level_index), &
                        & field_shift_factors_by_level(6,level_index)
            end do
            write(summary_output_unit,*)
        else
            write (summary_output_unit,'(//" Electron density in atomic units"//" Level  J Parity",8x,"DENS (a.u.)"/)')
            do level_index = 1,active_level_count
                write (summary_output_unit,'(1x,i3,5x,2a,3x,es20.9e3)') active_level_indices(level_index), &
                    format_j_label(level_two_j_plus_one(level_index)), &
                    parity_labels((level_parity_signs(level_index)+3)/2),contact_density_by_level(level_index)
            end do
        end if
        !
        ! Dealloc
        call release_groups()
        deallocate(field_shift_factors_by_level,contact_density_at_origin,density_fit_residual_per_mille)
    end subroutine calculate_isotope_shifts
end module calculate_isotope_shifts_interface
