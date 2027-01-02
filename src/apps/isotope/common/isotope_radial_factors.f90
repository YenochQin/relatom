! One set of denominators per isotope tabulation, shared by all ordered orbital pairs.
module isotope_radial_factors
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    use mathematical_constants, only: four_pi
    use radial_grid_state, only: radial_grid, transformed_grid_step
    use radial_wavefunctions, only: orbitals => current_radial_orbitals
    use relativistic_parameters, only: relativity
    implicit none (type, external)
    private

    integer, parameter, public :: contact_samples(3) = [10,12,14]
    type, public :: mass_denominators
        real(real64) :: step_squared, light_step
        real(real64) :: radius_squared(2:max_radial_points)
    end type
    type, public :: isotope_factors
        type(mass_denominators) :: mass
        real(real64) :: density_area(2:max_radial_points)
        real(real64) :: powers(2:max_radial_points,-2:-1)
    end type
    public :: prepare_mass_denominators, prepare_isotope_factors, pair_density, recoil_scale
contains
    subroutine prepare_mass_denominators(mass,last)
        type(mass_denominators), intent(out) :: mass
        integer, intent(in) :: last

        mass%step_squared = transformed_grid_step*transformed_grid_step
        mass%light_step = relativity%speed_of_light_au*transformed_grid_step
        mass%radius_squared(2:last) = radial_grid(2:last)*radial_grid(2:last)
    end subroutine

    subroutine prepare_isotope_factors(factors,last,fit_points)
        type(isotope_factors), intent(out) :: factors
        integer, intent(in) :: last, fit_points
        integer :: power, i, sample

        if (last > max_radial_points .or. fit_points > max_radial_points) error stop "Isotope grid extent exceeds capacity"
        call prepare_mass_denominators(factors%mass,last)
        ! Keep the original integer power, distinct from a reciprocal of r*r.
        do power = -2,-1
            factors%powers(2:last,power) = radial_grid(2:last)**power
        end do
        ! Preserve (4*pi*r)*r and avoid evaluating unused points beyond the fit.
        do i = 2,fit_points
            factors%density_area(i) = four_pi*radial_grid(i)*radial_grid(i)
        end do
        do sample = 1,size(contact_samples)
            i = contact_samples(sample)
            if (i > fit_points) factors%density_area(i) = four_pi*radial_grid(i)*radial_grid(i)
        end do
    end subroutine

    real(real64) function pair_density(bra,ket,i,area) result(density)
        integer, intent(in) :: bra,ket,i
        real(real64), intent(in) :: area

        density = (orbitals%large_components(i,bra)*orbitals%large_components(i,ket) + &
            orbitals%small_components(i,bra)*orbitals%small_components(i,ket))/area
    end function

    real(real64) function recoil_scale(integral) result(value)
        use atomic_calculation_state, only: nuclear_charge
        real(real64), intent(in) :: integral

        value = integral*nuclear_charge/relativity%speed_of_light_au
    end function
end module isotope_radial_factors
