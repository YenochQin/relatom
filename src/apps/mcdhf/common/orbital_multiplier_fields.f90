! Preserve the previous pair's two fields until a different partner is requested.
module orbital_multiplier_fields
    use iso_fortran_env, only: real64
    use radial_operations, only: integrate_one_electron_radial
    use orbital_multiplier, only: varied_pair_multiplier
    use grasp_parameters, only: max_radial_points
    use relativistic_parameters, only: relativity
    use fixed_orbital_flags, only: is_orbital_fixed
    use radial_grid_state, only: radial_point_count, radial_derivative_over_radius
    use radial_potential, only: orbital_y_potential
    use scf_radial_potentials, only: large_exchange_source, small_exchange_source
    use scf_iteration_state, only: orbital_occupation_weights
    use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
    use radial_wavefunctions, only: orbitals=>current_radial_orbitals
    use radial_quadrature, only: integrate_radial_grid
    implicit none (type,external)
    private
    public :: multiplier_value
    type, public :: orbital_field
        integer :: orbital=0
        real(real64) :: direct(max_radial_points),large(max_radial_points),small(max_radial_points)
    contains
        procedure :: store
    end type
contains
    subroutine store(self,index)
        class(orbital_field), intent(inout) :: self
        integer, intent(in) :: index
        self%orbital = index
        self%direct(:radial_point_count) = orbital_y_potential(:radial_point_count)
        self%large(:radial_point_count) = large_exchange_source(:radial_point_count)
        self%small(:radial_point_count) = small_exchange_source(:radial_point_count)
    end subroutine

    real(real64) function multiplier_value(left,right,ranks) result(value)
        type(orbital_field), intent(in) :: left,right
        integer, intent(in) :: ranks
        integer :: a,b
        a=left%orbital
        b=right%orbital
        integration_last_index=max(orbitals%last_grid_index(a),orbitals%last_grid_index(b))
        if (is_orbital_fixed(b)) then
            value=fixed_partner(left,b,ranks)
        else if (is_orbital_fixed(a)) then
            value=fixed_partner(right,a,ranks)
        else
            value=varied_pair_multiplier(a,b,orbital_occupation_weights(a),orbital_occupation_weights(b), &
                left%direct,right%direct,left%large,right%large,left%small,right%small,ranks)
        end if
    end function

    real(real64) function fixed_partner(field,fixed,ranks) result(value)
        type(orbital_field), intent(in) :: field
        integer, intent(in) :: fixed,ranks
        integer :: j,k
        real(real64) :: potential,one_electron
        k=field%orbital
        radial_workspace_a(1)=0.0_real64
        do j=2,integration_last_index
            radial_workspace_a(j)=radial_derivative_over_radius(j)*((orbitals%large_components(j,fixed)*field%small(j) &
                -orbitals%small_components(j,fixed)*field%large(j))*relativity%speed_of_light_au &
                +(orbitals%large_components(j,fixed)*orbitals%large_components(j,k) &
                +orbitals%small_components(j,fixed)*orbitals%small_components(j,k))*field%direct(j))
        end do
        call integrate_radial_grid(potential)
        one_electron=integrate_one_electron_radial(fixed,k,1)
        value=(potential-one_electron/ranks)*orbital_occupation_weights(k)
    end function
end module orbital_multiplier_fields
