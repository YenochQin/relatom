module mpi_radial_wavefunction_reader
    implicit none (type, external)

    ! Module interface
    private
    public :: read_mpi_radial_wavefunction_records
contains
    ! Read orbital records on rank 0 and interpolate the broadcast wavefunctions on each rank.
    subroutine read_mpi_radial_wavefunction_records (wavefunction_input_unit, load_status)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_orbital_metadata, &
            read_orbital_payload
        use mpi_io_errors, only: fail_input_io_mpi, abort_input_mpi

        use, intrinsic :: iso_fortran_env, only: real64
        use coulomb_parameters, only: squared_nuclear_coupling, orbital_origin_exponent
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: nuclear_charge
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_kappa, orbital_origin_exponents, &
            orbital_principal_n
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_rank
        use radial_input_operations, only: project_record, begin_basis,finish_basis
        use mpi_utilities, only: finalize_mpi_runtime
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: wavefunction_input_unit
        integer, intent(out) :: load_status

        type(wavefunction_layout) :: layout

        ! Local declarations
        integer :: storage_status
        integer :: orbital_index
        integer :: read_status, file_principal_n, file_kappa, file_grid_size
        logical :: valid_origin
        real(real64) :: coupling_squared
        real(real64) :: file_energy_parameter, file_origin_coefficient
        real(real64), allocatable :: file_large_component(:), file_small_component(:), file_radial_grid(:)
        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, storage_status)
        if (storage_status /= 0) &
            call fail_input_io_mpi(storage_status, wavefunction_input_unit, "Cannot allocate radial orbital set")

        ! Prepare the point-nucleus origin exponent. Finite nuclei use the absolute value of kappa.
        coupling_squared = squared_nuclear_coupling(nuclear_charge, relativity)

        do orbital_index = 1, orbital_count
            ! Initialize the negative-energy sentinel used by the (n, kappa) record matcher.
            orbital_energy_parameters(orbital_index) = -1.0_real64
            call orbital_origin_exponent(orbital_kappa(orbital_index), nuclear_model_parameter_count /= 0, &
                coupling_squared, orbital_origin_exponents(orbital_index), valid_origin)
            if (.not. valid_origin) then
                call finalize_mpi_runtime ("lodrwfmpi: Inappropriate gamma", mpi_rank)
            end if
        end do
        if (mpi_rank == 0) then
            call begin_basis(wavefunction_input_unit, layout, read_status)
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
                call project_record(file_large_component, file_small_component, file_radial_grid, &
                    orbital_index, abort_input_mpi)
            end do

            deallocate(file_large_component, file_small_component, file_radial_grid)
        end do
        ! Return failure if fewer orbital matches were loaded than requested.
        call finish_basis(load_status)
    end subroutine read_mpi_radial_wavefunction_records
end module mpi_radial_wavefunction_reader
