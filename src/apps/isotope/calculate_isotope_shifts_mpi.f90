! Coordinate the MPI calculation of electronic factors for relativistic isotope shifts.
module calculate_isotope_shifts_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_isotope_shifts_mpi
contains

    ! Reduce the contributions from all CSF columns before rank 0 writes the report.
    subroutine calculate_isotope_shifts_mpi (state_name, mixing_level_ends)
        ! Module dependencies
        use calculation_file_units, only: one_body_cache_unit, summary_output_unit, two_body_cache_unit
        use csf_progress, only: report_csf_completion
        use, intrinsic :: iso_fortran_env, only: real64, error_unit, output_unit
        use, intrinsic :: ieee_arithmetic, only: ieee_round_type, ieee_get_rounding_mode, ieee_nearest, operator(==)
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
        use isotope_direct_rows, only: direct_rows
        use isotope_direct_blocks, only: isotope_direct_block_view
        use mpi_state, only: mpi_barrier, mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_rank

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
        use open_isotope_shift_angular_cache_interface, only: open_isotope_shift_angular_cache, &
            create_angular_cache, reopen_angular_cache, set_cache_abort_handler

        ! Module dependencies
        use mpi_io_errors, only: fail_input_io_mpi
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi

        ! Procedure interfaces
        use read_field_shift_factors_interface, only: read_field_shift_factors
        use read_seltzer_field_shift_factors_interface, only: read_seltzer_field_shift_factors
        use seltzer_field_shift, only: calculate_seltzer_field_shift_factors
        use read_field_shift_factors_mpi_interface, only: read_field_shift_factors_mpi
        use seltzer_factor_input_mpi, only: read_seltzer_field_shift_factors_mpi
        use calculate_field_shift_factors_interface, only: calculate_field_shift_factors
        use calculate_field_shift_factors_mpi_interface, only: calculate_field_shift_factors_mpi
        use seltzer_field_shift_mpi, only: calculate_seltzer_field_shift_factors_mpi
        use read_specific_mass_shift_interface, only: read_specific_mass_shift
        use read_specific_mass_shift_mpi_interface, only: read_specific_mass_shift_mpi
        use calculate_specific_mass_shift_interface, only: calculate_specific_mass_shift
        use calculate_specific_mass_shift_mpi_interface, only: calculate_specific_mass_shift_mpi
        use fit_electron_density_interface, only: fit_electron_density, density_fit_point_count

        ! Module dependencies
        use mpi_utilities, only: reduce_mpi_real_sum_to_root
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name
        integer, intent(in) :: mixing_level_ends(:)

        ! Local declarations
        integer :: storage_status
        type(isotope_direct_block_view) :: direct_blocks
        type(direct_rows) :: rows
        type(ieee_round_type) :: rounding_mode
        real(real64), pointer :: orbital_density_profiles(:, :, :)
        real(real64), pointer   :: level_electron_density_profiles(:, :)
        real(real64), pointer   :: field_shift_factors_by_level(:, :)
        real(real64), pointer     :: contact_density_at_origin(:)
        real(real64), pointer     :: density_fit_residual_per_mille(:)
        real(real64) :: vinti_integrals(max_orbitals, max_orbitals), recoil_corrected_vinti_integrals(max_orbitals, max_orbitals)
        real(real64) :: contact_density_integrals(max_orbitals, max_orbitals), total_nms_integrals(max_orbitals, &
            & max_orbitals), radius_integrals(max_orbitals, max_orbitals), &
            radius_squared_integrals(max_orbitals, max_orbitals), inverse_radius_integrals(max_orbitals, max_orbitals), &
            inverse_radius_squared_integrals(max_orbitals, max_orbitals), &
            leading_nms_integrals(max_orbitals, max_orbitals)
        real(real64) :: reduced_rank1_angular_element, leading_sms_hz_u, leading_nms_hz_u
        logical :: two_body_cache_available, one_body_cache_available, compute_higher_order_field_shift, save_angular_cache, &
            & write_cache_on_root
        integer :: level_index, table_ket_orbital_index, one_body_cache_mode, two_body_cache_mode, &
            & nuclear_density_grid_point_count, higher_order_field_shift_flag
        integer :: table_bra_orbital_index
        integer :: one_body_cache_available_flag, two_body_cache_available_flag, write_cache_on_root_flag, cache_status
        call set_cache_abort_handler(terminal_abort)
        one_body_cache_mode = 0
        two_body_cache_mode = 0
        higher_order_field_shift_flag = 0
        one_body_cache_available_flag = 0
        two_body_cache_available_flag = 0
        write_cache_on_root_flag = 0

        if (mpi_rank == 0) then
            compute_higher_order_field_shift = read_yes_no( &
                "Compute higher order field shift electronic factors? (y/n)", abort_handler=terminal_abort)
            if (compute_higher_order_field_shift) then
                higher_order_field_shift_flag = 1
            else
                higher_order_field_shift_flag = 0
            end if
        end if
        call mpi_bcast(higher_order_field_shift_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        compute_higher_order_field_shift = higher_order_field_shift_flag == 1

        nuclear_density_grid_point_count = 0
        if (compute_higher_order_field_shift) nuclear_density_grid_point_count = &
            & density_fit_point_count(radial_grid(:radial_point_count), &
            nuclear_model_parameter_count, nuclear_model_parameters)
        allocate( level_electron_density_profiles(active_level_count,nuclear_density_grid_point_count), &
            & orbital_density_profiles(max_orbitals,max_orbitals,nuclear_density_grid_point_count) )
        orbital_density_profiles(:,:,:) = 0.0_real64
        level_electron_density_profiles(:,:) = 0.0_real64
        allocate( field_shift_factors_by_level(6,active_level_count),contact_density_at_origin(active_level_count), &
            density_fit_residual_per_mille(active_level_count) )

        allocate(leading_sms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate leading_sms_by_level"
        allocate(total_sms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate total_sms_by_level"
        allocate(contact_density_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate contact_density_by_level"
        allocate(total_nms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate total_nms_by_level"
        allocate(radius_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate radius_by_level"
        allocate(radius_squared_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate radius_squared_by_level"
        allocate(inverse_radius_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate inverse_radius_by_level"
        allocate(inverse_radius_squared_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate inverse_radius_squared_by_level"
        allocate(leading_nms_by_level(active_level_count), stat=storage_status)
        if (storage_status /= 0) error stop "calculate_isotope_shifts_mpi: cannot allocate leading_nms_by_level"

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

        do table_bra_orbital_index = 1,orbital_count
            do table_ket_orbital_index = 1,orbital_count
                if (table_bra_orbital_index/=table_ket_orbital_index) then
                    reduced_rank1_angular_element = reduced_angular_element(orbital_kappa(table_bra_orbital_index),1, &
                        & orbital_kappa(table_ket_orbital_index))
                    if (abs(reduced_rank1_angular_element) > matrix_element_screening_cutoff) then
                        vinti_integrals  (table_bra_orbital_index,table_ket_orbital_index) = &
                            & vinti_radial_integral(table_bra_orbital_index,table_ket_orbital_index)
                        recoil_corrected_vinti_integrals(table_bra_orbital_index,table_ket_orbital_index) = &
                            & vinti_integrals(table_bra_orbital_index, &
                            & table_ket_orbital_index) &
                            + specific_mass_shift_radial_integral_2(table_bra_orbital_index,table_ket_orbital_index)/ &
                                & reduced_rank1_angular_element                                &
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

        if (mpi_rank == 0) then
            call open_isotope_shift_angular_cache(state_name,one_body_cache_available,1,cache_status,one_body_cache_unit)
            if (cache_status /= 0) call fail_input_io_mpi(cache_status,one_body_cache_unit, &
                & "isotope: one-body angular cache "//trim(state_name))
            if (one_body_cache_available) then
                close(one_body_cache_unit,iostat=cache_status)
                if (cache_status /= 0) call fail_input_io_mpi(cache_status, one_body_cache_unit, &
                    "isotope: close one-body angular cache")
            end if
            call open_isotope_shift_angular_cache(state_name,two_body_cache_available,2,cache_status,two_body_cache_unit)
            if (cache_status /= 0) call fail_input_io_mpi(cache_status,two_body_cache_unit, &
                & "isotope: two-body angular cache "//trim(state_name))
            if (two_body_cache_available) then
                close(two_body_cache_unit,iostat=cache_status)
                if (cache_status /= 0) call fail_input_io_mpi(cache_status, two_body_cache_unit, &
                    "isotope: close two-body angular cache")
            end if
            one_body_cache_available_flag = merge(1, 0, one_body_cache_available)
            two_body_cache_available_flag = merge(1, 0, two_body_cache_available)
            if ((.not. one_body_cache_available) .and. (.not. two_body_cache_available)) then
                write (output_unit, *) " Save ang. coefficients of one- and two-body op.?"
                save_angular_cache = read_yes_no(abort_handler=terminal_abort)
                write (output_unit, *)
                if(save_angular_cache) then
                    one_body_cache_mode = 1
                    two_body_cache_mode = 1
                end if
            else if (.not. one_body_cache_available) then
                write (output_unit, *) " Save ang. coefficients of one-body op. ?"
                save_angular_cache = read_yes_no(abort_handler=terminal_abort)
                write (output_unit, *)
                if(save_angular_cache) one_body_cache_mode = 1
            else if (.not. two_body_cache_available) then
                write (output_unit, *) " Save ang. coefficients of two-body op. ?"
                save_angular_cache = read_yes_no(abort_handler=terminal_abort)
                write (output_unit, *)
                if(save_angular_cache) two_body_cache_mode = 1
            end if
        end if
        call mpi_bcast(one_body_cache_available_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(two_body_cache_available_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(one_body_cache_mode, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call mpi_bcast(two_body_cache_mode, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        one_body_cache_available = one_body_cache_available_flag == 1
        two_body_cache_available = two_body_cache_available_flag == 1
        if (mpi_rank == 0) then
            ! Saving angular coefficients still has to stay on the root
            ! process because the serial file format is shared.
            write_cache_on_root = ((.not. one_body_cache_available .and. one_body_cache_mode == 1) .or. &
                (.not. two_body_cache_available .and. two_body_cache_mode == 1))
            write_cache_on_root_flag = merge(1, 0, write_cache_on_root)
        end if
        call mpi_bcast(write_cache_on_root_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        write_cache_on_root = write_cache_on_root_flag == 1

        if (write_cache_on_root) then
            call mpi_barrier(mpi_comm_world, mpi_error_code)
            if (mpi_rank == 0) then
                if (one_body_cache_available) then
                    call reopen_angular_cache(state_name,1,one_body_cache_unit)
                    if (compute_higher_order_field_shift) then
                        call read_seltzer_field_shift_factors(contact_density_integrals,total_nms_integrals, &
                            & radius_integrals,radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals, &
                            leading_nms_integrals,orbital_density_profiles,level_electron_density_profiles, &
                                & nuclear_density_grid_point_count, distributed=.true.)
                    else
                        call read_field_shift_factors(contact_density_integrals,total_nms_integrals,radius_integrals, &
                            & radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals, &
                            & leading_nms_integrals, distributed=.true.)
                    end if
                    close(one_body_cache_unit)
                else
                    if (one_body_cache_mode == 1) then
                        call create_angular_cache(state_name,1,one_body_cache_unit)
                    end if
                    if (compute_higher_order_field_shift) then
                        call calculate_seltzer_field_shift_factors(one_body_cache_mode,contact_density_integrals, &
                            & total_nms_integrals,radius_integrals,radius_squared_integrals,inverse_radius_integrals, &
                            & inverse_radius_squared_integrals, &
                            leading_nms_integrals,orbital_density_profiles,level_electron_density_profiles, &
                                & nuclear_density_grid_point_count, distributed=.true.)
                    else
                        call calculate_field_shift_factors(one_body_cache_mode,contact_density_integrals, &
                            & total_nms_integrals,radius_integrals,radius_squared_integrals,inverse_radius_integrals, &
                            & inverse_radius_squared_integrals,leading_nms_integrals, distributed=.true.)
                    end if
                end if

                if (two_body_cache_available) then
                    call reopen_angular_cache(state_name,2,two_body_cache_unit)
                    call read_specific_mass_shift(vinti_integrals,recoil_corrected_vinti_integrals, distributed=.true.)
                    close(two_body_cache_unit)
                else
                    if (two_body_cache_mode == 1) then
                        call create_angular_cache(state_name,2,two_body_cache_unit)
                    end if
                    call calculate_specific_mass_shift(two_body_cache_mode,vinti_integrals,recoil_corrected_vinti_integrals, &
                        distributed=.true.)
                end if
            end if
            call mpi_barrier(mpi_comm_world, mpi_error_code)
        else
            if (.not. one_body_cache_available .or. .not. two_body_cache_available) then
                if (mpi_rank == 0) call direct_blocks%initialize(mixing_level_ends)
                call mpi_bcast(direct_blocks%block_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
                if (direct_blocks%block_count > 0) then
                    call mpi_bcast(direct_blocks%level_ends, direct_blocks%block_count, mpi_integer, 0, &
                        mpi_comm_world, mpi_error_code)
                    ! Outputs start at +0. With round-to-nearest, adding a
                    ! structural zero of either sign preserves each partial sum.
                    call ieee_get_rounding_mode(rounding_mode)
                    direct_blocks%limit_levels = rounding_mode == ieee_nearest
                end if
                call rows%initialize(.not. one_body_cache_available, .not. two_body_cache_available)
            end if

            if (one_body_cache_available) then
                call reopen_angular_cache(state_name,1,one_body_cache_unit)
                if (compute_higher_order_field_shift) then
                    call read_seltzer_field_shift_factors_mpi(contact_density_integrals,total_nms_integrals, &
                        & radius_integrals,radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals, &
                        leading_nms_integrals,orbital_density_profiles,level_electron_density_profiles, &
                            & nuclear_density_grid_point_count)
                else
                    call read_field_shift_factors_mpi(contact_density_integrals,total_nms_integrals,radius_integrals, &
                        & radius_squared_integrals,inverse_radius_integrals,inverse_radius_squared_integrals,leading_nms_integrals)
                end if
                close(one_body_cache_unit)
            else
                if(compute_higher_order_field_shift) then
                    call calculate_seltzer_field_shift_factors_mpi(direct_blocks,rows, &
                        one_body_cache_mode,contact_density_integrals, &
                        & total_nms_integrals,radius_integrals,radius_squared_integrals,inverse_radius_integrals, &
                        & inverse_radius_squared_integrals, &
                        leading_nms_integrals,orbital_density_profiles,level_electron_density_profiles, &
                            & nuclear_density_grid_point_count)
                else
                    call calculate_field_shift_factors_mpi(direct_blocks,rows,one_body_cache_mode,contact_density_integrals, &
                        & total_nms_integrals,radius_integrals,radius_squared_integrals,inverse_radius_integrals, &
                        & inverse_radius_squared_integrals,leading_nms_integrals)
                end if
            end if

            if (two_body_cache_available) then
                call reopen_angular_cache(state_name,2,two_body_cache_unit)
                call read_specific_mass_shift_mpi(vinti_integrals,recoil_corrected_vinti_integrals)
                close(two_body_cache_unit)
            else
                call calculate_specific_mass_shift_mpi(direct_blocks,rows,two_body_cache_mode,vinti_integrals, &
                    recoil_corrected_vinti_integrals)
            end if

            call rows%release()
            call mpi_barrier(mpi_comm_world, mpi_error_code)

            call reduce_mpi_real_sum_to_root(leading_sms_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(total_sms_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(contact_density_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(total_nms_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(radius_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(radius_squared_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(inverse_radius_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(inverse_radius_squared_by_level(:), active_level_count)
            call reduce_mpi_real_sum_to_root(leading_nms_by_level(:), active_level_count)
            if (compute_higher_order_field_shift) call reduce_mpi_real_sum_to_root(level_electron_density_profiles(:,:), &
                & active_level_count* &
                nuclear_density_grid_point_count)
        end if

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
        end if

        if (associated(leading_sms_by_level)) then
            deallocate(leading_sms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: leading_sms_by_level is not allocated"
        end if
        if (associated(total_sms_by_level)) then
            deallocate(total_sms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: total_sms_by_level is not allocated"
        end if
        if (associated(contact_density_by_level)) then
            deallocate(contact_density_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: contact_density_by_level is not allocated"
        end if
        if (associated(total_nms_by_level)) then
            deallocate(total_nms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: total_nms_by_level is not allocated"
        end if
        if (associated(radius_by_level)) then
            deallocate(radius_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: radius_by_level is not allocated"
        end if
        if (associated(radius_squared_by_level)) then
            deallocate(radius_squared_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: radius_squared_by_level is not allocated"
        end if
        if (associated(inverse_radius_by_level)) then
            deallocate(inverse_radius_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: inverse_radius_by_level is not allocated"
        end if
        if (associated(inverse_radius_squared_by_level)) then
            deallocate(inverse_radius_squared_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: inverse_radius_squared_by_level is not allocated"
        end if
        if (associated(leading_nms_by_level)) then
            deallocate(leading_nms_by_level)
        else
            write(error_unit,'(a)') "calculate_isotope_shifts_mpi: leading_nms_by_level is not allocated"
        end if

        return
    end subroutine calculate_isotope_shifts_mpi
end module calculate_isotope_shifts_mpi_interface
