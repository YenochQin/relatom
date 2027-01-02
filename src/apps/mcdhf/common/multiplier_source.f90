module multiplier_source
    use iso_fortran_env, only: real64
    use grasp_parameters, only: orbital_index_radix
    use relativistic_parameters, only: relativity
    use atomic_calculation_state, only: working_tolerance
    use radial_grid_state, only: radial_grid
    use orbital_lagrange_multipliers, only: lagrange_multiplier_values,lagrange_orbital_pair_labels,lagrange_multiplier_count
    use scf_radial_potentials, only: large_exchange_source,small_exchange_source
    use scf_iteration_state, only: orbital_occupation_weights
    use radial_wavefunctions, only: current_radial_orbitals
    use radial_status, only: positive_finite
    implicit none (type, external)
    private
    public :: multiplier_scales, multiplier_partner, add_partner
contains
    subroutine multiplier_scales(orbital_index,mpi_process_count,cutoff,normalization,rank_scale)
        integer, intent(in) :: orbital_index,mpi_process_count
        real(real64), intent(out) :: cutoff,normalization,rank_scale
        if (.not.positive_finite(orbital_occupation_weights(orbital_index))) error stop "Invalid multiplier occupation"
        cutoff = working_tolerance*0.01_real64
        normalization = 1.0_real64/(orbital_occupation_weights(orbital_index)*relativity%speed_of_light_au)
        ! Retain the previous multiplication order for every included source.
        rank_scale = normalization/mpi_process_count
    end subroutine

    integer function multiplier_partner(orbital_index,multiplier_index,eps,multiplier_normalization) result(partner)
        integer, intent(in) :: orbital_index,multiplier_index
        real(real64), intent(in) :: eps,multiplier_normalization
        integer :: first_orbital_index,second_orbital_index,packed_orbital_pair
        partner=0
        packed_orbital_pair = lagrange_orbital_pair_labels(multiplier_index)
        first_orbital_index = packed_orbital_pair/orbital_index_radix
        second_orbital_index = packed_orbital_pair - orbital_index_radix*first_orbital_index
        if (orbital_index == first_orbital_index) then
            partner = second_orbital_index
        else if (orbital_index == second_orbital_index) then
            partner = first_orbital_index
        else
            return
        end if
        if (abs(lagrange_multiplier_values(multiplier_index)*multiplier_normalization) < eps) partner=0
    end function

    subroutine add_partner(partner_orbital_index,scaled_multiplier)
        integer, intent(in) :: partner_orbital_index
        real(real64), intent(in) :: scaled_multiplier
        integer :: partner_last_grid_index,radial_index
        real(real64) :: radius_weighted_multiplier
        partner_last_grid_index = current_radial_orbitals%last_grid_index(partner_orbital_index)
        do radial_index = 1, partner_last_grid_index
            radius_weighted_multiplier = scaled_multiplier*radial_grid(radial_index)
            large_exchange_source(radial_index) = large_exchange_source(radial_index) + radius_weighted_multiplier* &
                current_radial_orbitals%small_components(radial_index,partner_orbital_index)
            small_exchange_source(radial_index) = small_exchange_source(radial_index) - radius_weighted_multiplier* &
                current_radial_orbitals%large_components(radial_index,partner_orbital_index)
        end do
    end subroutine
end module multiplier_source
