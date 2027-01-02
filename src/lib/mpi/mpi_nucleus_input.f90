module mpi_nucleus_input
    use mpi_io_errors, only: check_mpi_status
    implicit none (type, external)

    ! Module interface
    private
    public :: read_mpi_nucleus_data
contains
    ! Read nucleus.nml on rank zero, then broadcast the converted nuclear parameters and isotope properties.
    subroutine read_mpi_nucleus_data (nucleus_file_path)

        ! Module dependencies
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_integer, mpi_rank
        use atomic_calculation_state, only: nuclear_mass_in_electron_masses, nuclear_charge
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use isotope_properties, only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
        use radial_grid_factors, only: invalidate_nuclear_potential
        use nucleus_data_input, only: read_nucleus_data
        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)

        ! Arguments
        character (len = *), intent(in) :: nucleus_file_path
        if (mpi_rank /= 0) call invalidate_nuclear_potential()
        if (mpi_rank == 0) call read_nucleus_data (nucleus_file_path, abort_input_mpi)

        call mpi_bcast (nuclear_charge,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_charge")
        call mpi_bcast (nuclear_mass_in_electron_masses,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_mass_in_electron_masses")
        call mpi_bcast (nuclear_model_parameters,size(nuclear_model_parameters),mpi_double_precision,0,mpi_comm_world, &
            mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_model_parameters")
        call mpi_bcast (nuclear_model_parameter_count,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_model_parameter_count")
        call mpi_bcast (nuclear_spin,1,mpi_double_precision,0,mpi_comm_world,mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_spin")
        call mpi_bcast (nuclear_magnetic_dipole_moment,1,mpi_double_precision,0,mpi_comm_world, &
            mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_magnetic_dipole_moment")
        call mpi_bcast (nuclear_electric_quadrupole_moment,1,mpi_double_precision,0,mpi_comm_world, &
            mpi_error_code)
        call check_mpi_status(mpi_error_code,"bcast nuclear_electric_quadrupole_moment")

        return
    end subroutine read_mpi_nucleus_data
end module mpi_nucleus_input
