! Match radial records to the orbital basis by n and kappa, then interpolate and orthogonalize the loaded
! orbitals.
module radial_wavefunction_records
    implicit none (type, external)

    ! Module interface
    private
    public :: read_radial_wavefunction_records
contains
    subroutine read_radial_wavefunction_records(wavefunction_input_unit, load_status)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_orbital_metadata, &
            read_orbital_payload
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state,           only: speed_of_light_au, nuclear_charge
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_kappa, orbital_origin_exponents, &
            orbital_principal_n
        use radial_wavefunctions, only: allocate_radial_orbital_set, current_radial_orbitals
        use radial_input_operations, only: project_record, begin_basis,finish_basis
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: wavefunction_input_unit
        integer, intent(out) :: load_status

        type(wavefunction_layout) :: layout

        ! Local declarations
        integer :: storage_status
        integer :: orbital_index, abs_orbital_kappa, read_status, file_principal_n, &
            & file_kappa, file_grid_size
        real(real64) :: charge_times_alpha_squared, kappa_squared, file_energy_parameter, file_origin_coefficient
        real(real64), allocatable :: file_large_component(:), file_small_component(:), file_radial_grid(:)
        write (output_unit, *) "Reading radial wavefunctions"
        call allocate_radial_orbital_set(current_radial_orbitals, orbital_count, storage_status)
        if (storage_status /= 0) error stop "radial_wavefunction_records: cannot allocate radial orbital set"

        charge_times_alpha_squared = nuclear_charge/speed_of_light_au
        charge_times_alpha_squared = charge_times_alpha_squared*charge_times_alpha_squared
        do orbital_index = 1, orbital_count
            orbital_energy_parameters(orbital_index) = -1.0_real64
            abs_orbital_kappa = abs(orbital_kappa(orbital_index))
            if (nuclear_model_parameter_count > 0) then
                orbital_origin_exponents(orbital_index) = real(abs_orbital_kappa, kind=real64)
            else if (nuclear_model_parameter_count == 0) then
                kappa_squared = real(abs_orbital_kappa*abs_orbital_kappa, kind=real64)
                if (kappa_squared >= charge_times_alpha_squared) then
                    orbital_origin_exponents(orbital_index) = sqrt(kappa_squared - charge_times_alpha_squared)
                else
                    stop "read_radial_wavefunction_records: Inappropriate gamma"
                end if
            end if
        end do
        call begin_basis(wavefunction_input_unit, layout, read_status)
        if (read_status /= 0) error stop "Invalid radial wavefunction header"
        ! Load each binary record in file order and install it only in matching orbital slots.
        do
            call read_orbital_metadata(layout, file_principal_n, file_kappa, &
                file_energy_parameter, file_grid_size, read_status)
            if (is_iostat_end(read_status)) exit
            if (read_status /= 0) error stop "Invalid orbital metadata"
            allocate(file_large_component(file_grid_size), file_small_component(file_grid_size), &
                file_radial_grid(file_grid_size), stat=storage_status)
            if (storage_status /= 0) error stop "read_radial_wavefunction_records: cannot allocate orbital samples"

            call read_orbital_payload(layout, file_origin_coefficient, file_large_component, &
                file_small_component, file_radial_grid)

            do orbital_index = 1, orbital_count
                if (.not.(orbital_energy_parameters(orbital_index)<0.0_real64 .and. &
                    & file_principal_n==orbital_principal_n(orbital_index) .and. file_kappa==orbital_kappa(orbital_index))) cycle
                current_radial_orbitals%origin_parameters(orbital_index) = file_origin_coefficient
                orbital_energy_parameters(orbital_index) = file_energy_parameter
                call project_record(file_large_component, file_small_component, file_radial_grid, &
                    orbital_index)
            end do
            deallocate(file_large_component, file_small_component, file_radial_grid)
        end do
        call finish_basis(load_status)
    end subroutine read_radial_wavefunction_records
end module radial_wavefunction_records
