module mpi_radial_wavefunction_reader
    implicit none (type, external)

    ! Module interface
    private
    public :: read_mpi_radial_wavefunction_records
contains
    ! Read orbital records on rank 0 and interpolate the broadcast wavefunctions on each rank.
    subroutine read_mpi_radial_wavefunction_records (wavefunction_input_unit, load_status)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header, read_orbital_metadata, &
            read_orbital_payload
        use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output

        use, intrinsic :: iso_fortran_env, only: real64
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: speed_of_light_au, nuclear_charge
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_kappa, orbital_origin_exponents, &
            orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_rank
        use radial_orbital_interpolation, only: interpolate_radial_orbital
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals
        use mpi_utilities, only: finalize_mpi_runtime
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: wavefunction_input_unit
        integer, intent(out) :: load_status

        type(wavefunction_layout) :: layout

        ! Local declarations
        integer :: storage_status
        integer :: orbital_index, abs_orbital_kappa
        integer :: read_status, file_principal_n, file_kappa, file_grid_size
        real(real64) :: squared_charge_to_light_speed_ratio, kappa_squared
        real(real64) :: file_energy_parameter, file_origin_coefficient, original_norm_squared
        real(real64), allocatable :: file_large_component(:), file_small_component(:), file_radial_grid(:)
        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, storage_status)
        if (storage_status /= 0) &
            call fail_input_io_mpi(storage_status, wavefunction_input_unit, "Cannot allocate radial orbital set")

        ! Prepare the point-nucleus origin exponent. Finite nuclei use the absolute value of kappa.
        squared_charge_to_light_speed_ratio = nuclear_charge / speed_of_light_au
        squared_charge_to_light_speed_ratio = squared_charge_to_light_speed_ratio * squared_charge_to_light_speed_ratio

        do orbital_index = 1, orbital_count
            ! Initialize the negative-energy sentinel used by the (n, kappa) record matcher.
            orbital_energy_parameters(orbital_index) = -1.0_real64
            abs_orbital_kappa = abs (orbital_kappa(orbital_index))
            if (nuclear_model_parameter_count > 0) then
                orbital_origin_exponents(orbital_index) = real(abs_orbital_kappa, kind=real64)
            else if (nuclear_model_parameter_count == 0) then
                kappa_squared = real(abs_orbital_kappa*abs_orbital_kappa, kind=real64)
                if (kappa_squared >= squared_charge_to_light_speed_ratio) then
                    orbital_origin_exponents(orbital_index) = sqrt (kappa_squared-squared_charge_to_light_speed_ratio)
                else
                    call finalize_mpi_runtime ("lodrwfmpi: Inappropriate gamma", mpi_rank)
                end if
            end if
        end do
        if (rmcdhf_debug_flags(3) .and. mpi_rank == 0) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A,1X,A25,1X,A25)') &
                "Orbital", "orbital_energy_parameters", "original_norm_squared"
        end if
        if (mpi_rank == 0) then
            call read_wavefunction_header(wavefunction_input_unit, layout, read_status)
            if (read_status /= 0) call fail_input_io_mpi(read_status, wavefunction_input_unit, "Invalid radial wavefunction header")
        end if
        ! Broadcast the metadata and sample count before allocating the arrays for each orbital payload.
        do
            if (mpi_rank == 0) call read_orbital_metadata(layout, file_principal_n, file_kappa, &
                file_energy_parameter, file_grid_size, read_status)
            ! Send EOF and error status before any metadata or radial samples.
            call mpi_bcast (read_status,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
            if (is_iostat_end(read_status)) exit
            if (read_status /= 0) call fail_input_io_mpi(read_status, wavefunction_input_unit, "Invalid orbital metadata")
            call mpi_bcast (file_principal_n,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
            call mpi_bcast (file_kappa,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
            call mpi_bcast (file_grid_size,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
            call mpi_bcast (file_energy_parameter,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)

            allocate(file_large_component(file_grid_size), file_small_component(file_grid_size), &
                file_radial_grid(file_grid_size), stat=storage_status)
            if (storage_status /= 0) &
                call fail_input_io_mpi(storage_status, wavefunction_input_unit, "Cannot allocate orbital samples")

            if (mpi_rank == 0) then
                call read_orbital_payload(layout, file_origin_coefficient, file_large_component, &
                    file_small_component, file_radial_grid)
            end if

            call mpi_bcast (file_origin_coefficient,1,mpi_double_precision,0, &
                mpi_comm_world,mpi_error_code)
            call mpi_bcast (file_large_component,file_grid_size,mpi_double_precision,0, &
                mpi_comm_world,mpi_error_code)
            call mpi_bcast (file_small_component,file_grid_size,mpi_double_precision,0, &
                mpi_comm_world,mpi_error_code)
            call mpi_bcast (file_radial_grid,file_grid_size,mpi_double_precision,0, &
                mpi_comm_world,mpi_error_code)

            do orbital_index = 1, orbital_count
                if (.not.(orbital_energy_parameters(orbital_index) < 0.0_real64 .and. &
                    file_principal_n == orbital_principal_n(orbital_index) .and. &
                    file_kappa == orbital_kappa(orbital_index))) cycle
                if (file_grid_size < 2) call fail_input_io_mpi(0, wavefunction_input_unit, "Too few radial points")
                current_radial_orbitals%origin_parameters(orbital_index) = file_origin_coefficient
                orbital_energy_parameters(orbital_index) = file_energy_parameter
                ! Interpolate the replicated P and Q samples on each rank's working grid.
                call interpolate_radial_orbital(file_large_component, file_small_component, file_radial_grid, &
                    orbital_index, original_norm_squared, abort_input_mpi)
                if (rmcdhf_debug_flags(3) .and. mpi_rank == 0) then
                    call ensure_debug_output()
                    write (angular_debug_unit,'(3x,i2,a2,1x,es25.15e3,1x,es25.15e3)') &
                        orbital_principal_n(orbital_index), orbital_symmetry_labels(orbital_index), &
                        orbital_energy_parameters(orbital_index), original_norm_squared
                end if
            end do

            deallocate(file_large_component, file_small_component, file_radial_grid)
        end do
        if (rmcdhf_debug_flags(3) .and. mpi_rank == 0) then
            call ensure_debug_output()
            write (angular_debug_unit,*) " orbitals renormalised;"
        end if
        ! Return failure if fewer orbital matches were loaded than requested.
        if (any(current_radial_orbitals%last_grid_index == 0)) then
            deallocate(current_radial_orbitals)
            load_status = 1
            return
        end if
        ! Orthogonalize loaded orbitals within each kappa symmetry.
        call orthogonalize_radial_orbitals

        if (rmcdhf_debug_flags(3) .and. mpi_rank == 0) then
            call ensure_debug_output()
            write (angular_debug_unit,*) "orbitals orthogonalised and renormalised;"
        end if
        load_status = 0

        return
    end subroutine read_mpi_radial_wavefunction_records
end module mpi_radial_wavefunction_reader
