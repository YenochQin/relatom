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
        use atomic_calculation_state,           only: pi, nuclear_charge, machine_precision
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: integration_last_index
        use alternating_exponential_series, only: evaluate_alternating_exponential_series
        implicit none (type, external)

        ! Local declarations
        integer :: radial_index
        real(real64) :: half_density_radius, surface_diffuseness, radius_over_diffuseness, pi_squared, &
            diffuseness_over_radius, squared_diffuseness_ratio, cubed_diffuseness_ratio, s2mcba, s3mcba, &
            fermi_normalization_factor, &
            central_charge_density, extrm, zdisti
        logical :: form1, form2
        ! Initialize array to zero
        zdist(:radial_point_count) = 0.0_real64
        ! Fermi charge distribution
        if (nuclear_model_parameter_count == 2) then
            half_density_radius = nuclear_model_parameters(1)
            surface_diffuseness = nuclear_model_parameters(2)
            radius_over_diffuseness = half_density_radius/surface_diffuseness
            pi_squared = pi*pi
            diffuseness_over_radius = surface_diffuseness/half_density_radius
            squared_diffuseness_ratio = diffuseness_over_radius*diffuseness_over_radius
            cubed_diffuseness_ratio = squared_diffuseness_ratio*diffuseness_over_radius
            call evaluate_alternating_exponential_series ((-radius_over_diffuseness), s2mcba, s3mcba)
            fermi_normalization_factor = 1.0_real64 + pi_squared*squared_diffuseness_ratio - 6.0_real64* &
                cubed_diffuseness_ratio*s3mcba
            central_charge_density = 3.0_real64*nuclear_charge/(4.0_real64*pi*fermi_normalization_factor*half_density_radius**3)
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
