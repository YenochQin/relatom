! Evaluate the electronic factors used to calculate isotope shifts for selected levels.
module calculate_isotope_shifts_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_isotope_shifts
contains

    subroutine calculate_isotope_shifts (state_name)
        ! Module dependencies
        use calculation_file_units, only: one_body_cache_unit, summary_output_unit, two_body_cache_unit
        use csf_progress, only: report_csf_completion
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
        use grasp_parameters,    only: max_orbitals
        use debug_output_settings, only: matrix_element_screening_cutoff
        use atomic_calculation_state, only: electron_mass_u, hartree_to_wavenumber_cm, nuclear_charge, &
            speed_of_light_cm_per_s
        use radial_grid_state, only: radial_grid, radial_point_count
        use nuclear_model_parameters_state, only: nuclear_model_parameters, nuclear_model_parameter_count
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use orbital_csf_basis, only: csf_count, max_orbitals, orbital_count, orbital_kappa
        use isotope_shift_options, only: contact_density_by_level, total_nms_by_level, radius_by_level, &
            & radius_squared_by_level, inverse_radius_by_level, inverse_radius_squared_by_level, leading_nms_by_level, &
            & leading_sms_by_level, total_sms_by_level
        use angular_symmetry_labels, only: format_j_label, parity_labels
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues

        ! Procedure interfaces
        use field_shift_radial_integral_interface, only: field_shift_radial_integral

        ! Module dependencies
        use one_electron_radial_integral, only: integrate_one_electron_radial
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap

        ! Procedure interfaces
        use field_shift_radial_integral_vector_interface, only: field_shift_radial_integral_vector
        use normal_mass_shift_radial_integral_interface, only: normal_mass_shift_radial_integral

        ! Module dependencies
        use reduced_angular_matrix_element, only: reduced_angular_element

        ! Procedure interfaces
        use vinti_radial_integral_interface, only: vinti_radial_integral
        use specific_mass_shift_radial_integral_2_interface, only: specific_mass_shift_radial_integral_2
        use specific_mass_shift_radial_integral_3_interface, only: specific_mass_shift_radial_integral_3
        use open_isotope_shift_angular_cache_interface, only: open_isotope_shift_angular_cache, isotope_shift_cache_path

        ! Module dependencies
        use input_error_handling, only: fail_input_io
        use yes_no_input, only: read_yes_no

        ! Procedure interfaces
        use read_field_shift_factors_interface, only: read_field_shift_factors
        use calculate_field_shift_factors_interface, only: calculate_field_shift_factors
        use read_specific_mass_shift_interface, only: read_specific_mass_shift
        use calculate_specific_mass_shift_interface, only: calculate_specific_mass_shift
        use fit_electron_density_interface, only: fit_electron_density, density_fit_point_count
        use calculate_seltzer_field_shift_factors_interface, only: calculate_seltzer_field_shift_factors
        use read_seltzer_field_shift_factors_interface, only: read_seltzer_field_shift_factors

        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name

        ! Local declarations
        integer :: storage_status

        real(real64), pointer :: orbital_density_profiles(:, :, :)
        real(real64), pointer   :: level_electron_density_profiles(:, :)
        real(real64), pointer     :: field_shift_factors_by_level(:, :)
        real(real64), pointer     :: contact_density_at_origin(:)
        real(real64), pointer     :: density_fit_residual_per_mille(:)

        real(real64) :: vinti_integrals(max_orbitals, max_orbitals), recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)
        real(real64) :: contact_density_integrals(max_orbitals, max_orbitals), total_nms_integrals(max_orbitals, &
            & max_orbitals), radius_integrals(max_orbitals, max_orbitals), &
            radius_squared_integrals(max_orbitals, max_orbitals), inverse_radius_integrals(max_orbitals, max_orbitals), &
            inverse_radius_squared_integrals(max_orbitals, max_orbitals), &
            leading_nms_integrals(max_orbitals, max_orbitals)
        real(real64) :: reduced_rank1_angular_element, leading_sms_hz_u, leading_nms_hz_u
        logical :: save_angular_cache, compute_higher_order_field_shift, two_body_cache_available, one_body_cache_available
        integer :: level_index, table_ket_orbital_index, one_body_cache_mode, two_body_cache_mode, &
            nuclear_density_grid_point_count, cache_status
        integer :: table_bra_orbital_index

        ! Set the magnitude cutoff used for angular contributions.

        write(output_unit,*) "-------------------------------"
        write(output_unit,*) "calculate_isotope_shifts: Execution Begins ..."
        write(output_unit,*) "-------------------------------"

        compute_higher_order_field_shift = read_yes_no("Compute higher order field shift electronic factors? (y/n)")

        nuclear_density_grid_point_count = 0
        if (compute_higher_order_field_shift) nuclear_density_grid_point_count = &
            & density_fit_point_count(radial_grid(:radial_point_count), &
            nuclear_model_parameter_count, nuclear_model_parameters)
        allocate( level_electron_density_profiles(active_level_count,nuclear_density_grid_point_count), &
            & orbital_density_profiles(max_orbitals,max_orbitals,nuclear_density_grid_point_count) )

        orbital_density_profiles(:,:,:) = 0.0_real64
        level_electron_density_profiles(:,:) = 0.0_real64

        allocate( field_shift_factors_by_level(6,active_level_count),contact_density_at_origin(active_level_count), &
            density_fit_residual_per_mille(active_level_count) &
            & )

        ! Allocate storage for local arrays
        allocate(leading_sms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate leading_sms_by_level"
        allocate(total_sms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate total_sms_by_level"
        allocate(contact_density_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate contact_density_by_level"
        allocate(total_nms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate total_nms_by_level"
        allocate(radius_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate radius_by_level"
        allocate(radius_squared_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate radius_squared_by_level"
        allocate(inverse_radius_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate inverse_radius_by_level"
        allocate(inverse_radius_squared_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate inverse_radius_squared_by_level"
        allocate(leading_nms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts: cannot allocate leading_nms_by_level"

        ! Initialise
        do level_index = 1,active_level_count
            leading_sms_by_level(level_index)  = 0.0_real64
            total_sms_by_level(level_index)  = 0.0_real64
            contact_density_by_level(level_index) = 0.0_real64
            total_nms_by_level(level_index) = 0.0_real64
            radius_by_level(level_index) = 0.0_real64
            radius_squared_by_level(level_index) = 0.0_real64
            inverse_radius_by_level(level_index) = 0.0_real64
            inverse_radius_squared_by_level(level_index) = 0.0_real64
            leading_nms_by_level(level_index) = 0.0_real64
        end do

        ! Calculate all integrals needed for the volume shift calc.

        do table_bra_orbital_index = 1,orbital_count
            do table_ket_orbital_index = 1,orbital_count
                if (orbital_kappa(table_bra_orbital_index)==orbital_kappa(table_ket_orbital_index)) then
                    contact_density_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                        & field_shift_radial_integral(table_bra_orbital_index,table_ket_orbital_index)
                    if(compute_higher_order_field_shift) then
                        call field_shift_radial_integral_vector(table_bra_orbital_index,table_ket_orbital_index, &
                            & orbital_density_profiles, &
                            & nuclear_density_grid_point_count)
                    end if
                    call normal_mass_shift_radial_integral(table_bra_orbital_index,table_ket_orbital_index, &
                        & total_nms_integrals(table_bra_orbital_index,table_ket_orbital_index), &
                        & leading_nms_integrals(table_bra_orbital_index,table_ket_orbital_index))
                    radius_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                        & integrate_weighted_radial_overlap(table_bra_orbital_index,table_ket_orbital_index,1)
                    radius_squared_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                        & integrate_weighted_radial_overlap(table_bra_orbital_index,table_ket_orbital_index,2)
                    inverse_radius_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                        & integrate_weighted_radial_overlap(table_bra_orbital_index,table_ket_orbital_index,-1)
                    inverse_radius_squared_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                        & integrate_weighted_radial_overlap(table_bra_orbital_index,table_ket_orbital_index,-2)
                else
                    contact_density_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    orbital_density_profiles(table_bra_orbital_index,table_ket_orbital_index,:) = 0.0_real64
                    total_nms_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    radius_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    radius_squared_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    inverse_radius_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    inverse_radius_squared_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    leading_nms_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                end if
            end do
        end do
        ! Calculate and save the Vinti integrals
        do table_bra_orbital_index = 1,orbital_count
            do table_ket_orbital_index = 1,orbital_count
                if (table_bra_orbital_index/=table_ket_orbital_index) then
                    reduced_rank1_angular_element = reduced_angular_element(orbital_kappa(table_bra_orbital_index),1, &
                        & orbital_kappa(table_ket_orbital_index))
                    if (dabs(reduced_rank1_angular_element) > matrix_element_screening_cutoff) then
                        vinti_integrals  (table_bra_orbital_index,table_ket_orbital_index) = &
                            & vinti_radial_integral(table_bra_orbital_index,table_ket_orbital_index)
                        recoil_corrected_vinti_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                            & vinti_integrals(table_bra_orbital_index, &
                            & table_ket_orbital_index) &
                            + specific_mass_shift_radial_integral_2(table_bra_orbital_index,table_ket_orbital_index)/ &
                                & reduced_rank1_angular_element                         &
                            + specific_mass_shift_radial_integral_3(table_bra_orbital_index,table_ket_orbital_index)
                    else
                        vinti_integrals (table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                        recoil_corrected_vinti_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    end if
                else
                    vinti_integrals (table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                    recoil_corrected_vinti_integrals(table_bra_orbital_index,table_ket_orbital_index) = 0.0_real64
                end if
            end do
        end do
        ! Read reusable angular caches or offer to save newly computed coefficients.
        one_body_cache_mode = 0
        two_body_cache_mode = 0
        call open_isotope_shift_angular_cache(state_name,one_body_cache_available,1,cache_status,one_body_cache_unit)
        if (cache_status /= 0) call fail_input_io(cache_status,one_body_cache_unit, &
            & "isotope: one-body angular cache "//trim(state_name))
        call open_isotope_shift_angular_cache(state_name,two_body_cache_available,2,cache_status,two_body_cache_unit)
        if (cache_status /= 0) call fail_input_io(cache_status,two_body_cache_unit, &
            & "isotope: two-body angular cache "//trim(state_name))
        if ((.not. one_body_cache_available) .and. (.not. two_body_cache_available)) then
            write (output_unit, *) " Save ang. coefficients of one- and two-body op.?"
            save_angular_cache = read_yes_no ()
            write (output_unit, *)
            if(save_angular_cache) then
                one_body_cache_mode = 1
                two_body_cache_mode = 1
            end if
        else if (.not. one_body_cache_available) then
            write (output_unit, *) " Save ang. coefficients of one-body op. ?"
            save_angular_cache = read_yes_no ()
            write (output_unit, *)
            if(save_angular_cache) one_body_cache_mode = 1
        else if (.not. two_body_cache_available) then
            write (output_unit, *) " Save ang. coefficients of two-body op. ?"
            save_angular_cache = read_yes_no ()
            write (output_unit, *)
            if(save_angular_cache) two_body_cache_mode = 1
        end if
        if (one_body_cache_available) then
            ! The validated cache is open and positioned at its first record.
            if(compute_higher_order_field_shift) then
                call read_seltzer_field_shift_factors(contact_density_integrals,total_nms_integrals,radius_integrals, &
                    radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals, &
                    leading_nms_integrals,orbital_density_profiles,level_electron_density_profiles, &
                        & nuclear_density_grid_point_count)
            else
                call read_field_shift_factors(contact_density_integrals,total_nms_integrals,radius_integrals, &
                    & radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals,leading_nms_integrals)
            end if
            close(one_body_cache_unit)

        else
            ! Check if the user wants to save one-body ang. coeff.
            if(one_body_cache_mode ==1) then
                open(newunit=one_body_cache_unit, file=isotope_shift_cache_path(state_name, 1), &
                    status="REPLACE", form="UNFORMATTED")
            end if
            if(compute_higher_order_field_shift) then
                call calculate_seltzer_field_shift_factors(one_body_cache_mode,contact_density_integrals, &
                    & total_nms_integrals,radius_integrals, &
                    radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals,leading_nms_integrals, &
                    orbital_density_profiles,level_electron_density_profiles,nuclear_density_grid_point_count)
            else
                call calculate_field_shift_factors(one_body_cache_mode,contact_density_integrals,total_nms_integrals, &
                    & radius_integrals,radius_squared_integrals, &
                    inverse_radius_integrals,inverse_radius_squared_integrals,leading_nms_integrals)
            end if

        end if

        if (two_body_cache_available) then
            call read_specific_mass_shift(vinti_integrals,recoil_corrected_vinti_integrals)
            close(two_body_cache_unit)
        else
            ! Check if the user wants to save two-body ang. coeff.
            if(two_body_cache_mode==1) then
                open(newunit=two_body_cache_unit, file=isotope_shift_cache_path(state_name, 2), &
                    status="REPLACE", form="UNFORMATTED")
            end if
            call calculate_specific_mass_shift(two_body_cache_mode,vinti_integrals,recoil_corrected_vinti_integrals)
        end if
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
            if (dabs(leading_sms_hz_u) <= (10**8)) then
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
                    & nuclear_model_parameters,nuclear_density_grid_point_count,field_shift_factors_by_level(:,level_index), &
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
        if (associated(leading_sms_by_level)) then
            deallocate(leading_sms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: leading_sms_by_level is not allocated"
        end if
        if (associated(total_sms_by_level)) then
            deallocate(total_sms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: total_sms_by_level is not allocated"
        end if
        if (associated(contact_density_by_level)) then
            deallocate(contact_density_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: contact_density_by_level is not allocated"
        end if
        if (associated(total_nms_by_level)) then
            deallocate(total_nms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: total_nms_by_level is not allocated"
        end if
        if (associated(radius_by_level)) then
            deallocate(radius_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: radius_by_level is not allocated"
        end if
        if (associated(radius_squared_by_level)) then
            deallocate(radius_squared_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: radius_squared_by_level is not allocated"
        end if
        if (associated(inverse_radius_by_level)) then
            deallocate(inverse_radius_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: inverse_radius_by_level is not allocated"
        end if
        if (associated(inverse_radius_squared_by_level)) then
            deallocate(inverse_radius_squared_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: inverse_radius_squared_by_level is not allocated"
        end if
        if (associated(leading_nms_by_level)) then
            deallocate(leading_nms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts: leading_nms_by_level is not allocated"
        end if

        write(output_unit,*) "-------------------------------"
        write(output_unit,*) "calculate_isotope_shifts: Execution Finished ..."
        write(output_unit,*) "-------------------------------"

        return

        ! Electron density values

        ! Electronic factor values

        ! Field shift values

        ! Electron density header

        ! Electronic factors header

        ! Electronic field shift header

        return
    end subroutine calculate_isotope_shifts
end module calculate_isotope_shifts_interface
