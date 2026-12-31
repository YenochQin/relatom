! Coordinate the MPI calculation of electronic factors for relativistic isotope shifts.
module calculate_isotope_shifts_mpi_interface
    use application_config, only: cfg_flag
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_isotope_shifts_mpi
contains

    ! Reduce the contributions from all CSF columns before rank 0 writes the report.
    subroutine calculate_isotope_shifts_mpi(state_name, compute_higher_order_field_shift, mixing_level_ends)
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
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_rank

        use isotope_matrix_elements, only: isotope_terms, tabulate
        use isotope_sequence, only: contract
        use open_isotope_shift_angular_cache_interface, only: open_isotope_shift_angular_cache, &
            set_cache_abort_handler

        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_io_errors, only: terminal_abort => abort_input_mpi

        use fit_electron_density_interface, only: fit_electron_density, density_fit_point_count

        use isotope_fixed_groups, only: release_groups, level_electron_density_profiles => level_density_profiles
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name
        logical, intent(in) :: compute_higher_order_field_shift
        integer, intent(in) :: mixing_level_ends(:)

        ! Local declarations
        real(real64), pointer   :: field_shift_factors_by_level(:, :)
        real(real64), pointer     :: contact_density_at_origin(:)
        real(real64), pointer     :: density_fit_residual_per_mille(:)
        type(isotope_terms), allocatable :: terms
        real(real64) :: leading_sms_hz_u, leading_nms_hz_u
        integer :: level_index, cache_status
        logical :: write_cache_on_root
        integer :: one_body_cache_available_flag, two_body_cache_available_flag, write_cache_on_root_flag

        allocate(terms)
        terms%state = state_name
        terms%higher = compute_higher_order_field_shift
        call set_cache_abort_handler(terminal_abort)
        one_body_cache_available_flag = 0
        two_body_cache_available_flag = 0
        write_cache_on_root_flag = 0

        if (compute_higher_order_field_shift) terms%points = &
            & density_fit_point_count(radial_grid(:radial_point_count), &
            nuclear_model_parameter_count, nuclear_model_parameters)
        allocate(terms%density(max_orbitals,max_orbitals,terms%points))
        terms%density(:,:,:) = 0.0_real64
        allocate( field_shift_factors_by_level(6,active_level_count),contact_density_at_origin(active_level_count), &
            density_fit_residual_per_mille(active_level_count) )

        call tabulate(terms)

        if (mpi_rank == 0) then
            call open_isotope_shift_angular_cache(state_name,terms%one_hit,1,cache_status,one_body_cache_unit)
            if (cache_status /= 0) call fail_input_io_mpi(cache_status,one_body_cache_unit, &
                & "isotope: one-body angular cache "//trim(state_name))
            if (terms%one_hit) then
                close(one_body_cache_unit,iostat=cache_status)
                if (cache_status /= 0) call fail_input_io_mpi(cache_status, one_body_cache_unit, &
                    "isotope: close one-body angular cache")
            end if
            call open_isotope_shift_angular_cache(state_name,terms%sms_hit,2,cache_status,two_body_cache_unit)
            if (cache_status /= 0) call fail_input_io_mpi(cache_status,two_body_cache_unit, &
                & "isotope: two-body angular cache "//trim(state_name))
            if (terms%sms_hit) then
                close(two_body_cache_unit,iostat=cache_status)
                if (cache_status /= 0) call fail_input_io_mpi(cache_status, two_body_cache_unit, &
                    "isotope: close two-body angular cache")
            end if
            one_body_cache_available_flag = merge(1, 0, terms%one_hit)
            two_body_cache_available_flag = merge(1, 0, terms%sms_hit)
            if (cfg_flag("save_angular_cache")) then
                if (.not.terms%one_hit) terms%one_mode = 1
                if (.not.terms%sms_hit) terms%sms_mode = 1
            end if
        end if
        call mpi_bcast(one_body_cache_available_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(two_body_cache_available_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(terms%one_mode, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(terms%sms_mode, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        terms%one_hit = one_body_cache_available_flag == 1
        terms%sms_hit = two_body_cache_available_flag == 1
        if (mpi_rank == 0) then
            ! Saving angular coefficients still has to stay on the root
            ! process because the serial file format is shared.
            write_cache_on_root = ((.not. terms%one_hit .and. terms%one_mode == 1) .or. &
                (.not. terms%sms_hit .and. terms%sms_mode == 1))
            write_cache_on_root_flag = merge(1, 0, write_cache_on_root)
        end if
        call mpi_bcast(write_cache_on_root_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        write_cache_on_root = write_cache_on_root_flag == 1

        call contract(terms,write_cache_on_root,mixing_level_ends)

        if (mpi_rank == 0) then
            call report_csf_completion("Isotope CSF contractions", csf_count)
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
                        (total_sms_by_level(level_index)-leading_sms_by_level(level_index))*electron_mass_u* &
                            & hartree_to_wavenumber_cm* &
                            & speed_of_light_cm_per_s*(1.0e-6_real64), &
                        total_sms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s*( &
                            & 1.0e-6_real64)
                else
                    write (summary_output_unit,'(20x,3es20.9e3,2x,"(GHz u)")') leading_sms_hz_u*(1.0e-9_real64), &
                        (total_sms_by_level(level_index)-leading_sms_by_level(level_index))*electron_mass_u* &
                            & hartree_to_wavenumber_cm* &
                            & speed_of_light_cm_per_s*(1.0e-9_real64), &
                        total_sms_by_level(level_index)*electron_mass_u*hartree_to_wavenumber_cm*speed_of_light_cm_per_s*( &
                            & 1.0e-9_real64)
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
        end if

        call release_groups()
        deallocate(field_shift_factors_by_level,contact_density_at_origin,density_fit_residual_per_mille)
    end subroutine calculate_isotope_shifts_mpi
end module calculate_isotope_shifts_mpi_interface
