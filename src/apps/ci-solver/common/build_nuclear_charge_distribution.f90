! Tabulate the nuclear charge distribution for the radial potential integrals.
module build_nuclear_charge_distribution_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_nuclear_charge_distribution
contains

    ! Store the finite-nucleus Fermi density on the working grid in zdist.
    subroutine build_nuclear_charge_distribution
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: nuclear_charge, machine_precision
        use mathematical_constants, only: four_pi
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: integration_last_index
        use fermi_nucleus, only: fermi_profile_t, fermi_profile
        implicit none (type, external)

        ! Local declarations
        integer :: radial_index
        type(fermi_profile_t) :: profile
        real(real64) :: half_density_radius, surface_diffuseness, fermi_normalization_factor, &
            central_charge_density, extrm, zdisti
        logical :: form1, form2
        ! Initialize array to zero
        zdist(:radial_point_count) = 0.0_real64
        ! Fermi charge distribution
        if (nuclear_model_parameter_count == 2) then
            profile = fermi_profile(nuclear_model_parameters(1), nuclear_model_parameters(2))
            half_density_radius = profile%radius
            surface_diffuseness = profile%diffuseness
            fermi_normalization_factor = profile%density_normalization()
            central_charge_density = 3.0_real64*nuclear_charge/(four_pi*fermi_normalization_factor*half_density_radius**3)
            form1 = .true.
            form2 = .false.
            do radial_index = 1, radial_point_count
                if (form1) then
                    extrm = exp((radial_grid(radial_index)-half_density_radius)/surface_diffuseness)
                    zdist(radial_index) = central_charge_density/(1.0_real64 + extrm)
                    if (1.0_real64/extrm <= machine_precision) then
                        form1 = .false.
                        form2 = .true.
                    end if
                else if (form2) then
                    zdisti = central_charge_density*exp((-(radial_grid(radial_index)-half_density_radius)/surface_diffuseness))
                    if (abs(zdisti) > 0.0_real64) then
                        zdist(radial_index) = zdisti
                    else
                        integration_last_index = radial_index
                        exit
                    end if
                end if
            end do
        end if
        return
    end subroutine build_nuclear_charge_distribution
end module build_nuclear_charge_distribution_interface
