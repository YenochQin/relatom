! Add the Lagrange-multiplier terms that constrain orbital overlaps.
module apply_lagrange_constraints_interface
    use radial_status, only: positive_finite
    implicit none (type, external)

    ! Module interface
    private
    public :: apply_lagrange_constraints
contains

    ! Scale the multiplier source by the orbital occupation and the speed of light.
    ! Divide the shared term by the process count before MPI sums the rank-local exchange sources.
    subroutine apply_lagrange_constraints(orbital_index, mpi_process_count, frozen_flips)
        use scf_phase_analysis, only: phase_sign
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: orbital_index_radix
        use atomic_calculation_state, only: working_tolerance, speed_of_light_au
        use radial_grid_state, only: radial_grid
        use orbital_lagrange_multipliers, only: lagrange_multiplier_values, lagrange_orbital_pair_labels, lagrange_multiplier_count
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        use scf_iteration_state, only: orbital_occupation_weights
        use radial_wavefunctions, only: current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        integer, intent(in) :: mpi_process_count
        integer, optional, intent(in) :: frozen_flips(2)

        ! Local constants

        ! Local declarations
        integer :: multiplier_index, packed_orbital_pair, first_orbital_index, second_orbital_index, partner_orbital_index, &
            partner_last_grid_index, radial_index
        real(real64) :: eps, multiplier_normalization, rank_normalization, scaled_multiplier, radius_weighted_multiplier

        if (lagrange_multiplier_count == 0) return
        if (.not.positive_finite(orbital_occupation_weights(orbital_index))) error stop "Invalid multiplier occupation"
        eps = working_tolerance*0.01_real64
        multiplier_normalization = 1.0_real64/(orbital_occupation_weights(orbital_index)*speed_of_light_au)
        ! Retain the previous multiplication order for every included source.
        rank_normalization = multiplier_normalization/mpi_process_count
        do multiplier_index = 1, lagrange_multiplier_count
            ! Unpack the two orbital indices and select the partner of the current orbital.
            packed_orbital_pair = lagrange_orbital_pair_labels(multiplier_index)
            first_orbital_index = packed_orbital_pair/orbital_index_radix
            second_orbital_index = packed_orbital_pair - orbital_index_radix*first_orbital_index
            if (orbital_index == first_orbital_index) then
                partner_orbital_index = second_orbital_index
            else if (orbital_index == second_orbital_index) then
                partner_orbital_index = first_orbital_index
            else
                cycle
            end if
            ! Screen the physical source before partitioning it over ranks.
            if (abs(lagrange_multiplier_values(multiplier_index)*multiplier_normalization) < eps) cycle
            scaled_multiplier = lagrange_multiplier_values(multiplier_index)*rank_normalization
            ! B changes the partner alone. In C the multiplier has the
            ! same sign factor as its partner, so the two signs cancel.
            if (present(frozen_flips)) scaled_multiplier = scaled_multiplier*phase_sign(partner_orbital_index,frozen_flips)
            partner_last_grid_index = current_radial_orbitals%last_grid_index(partner_orbital_index)
            do radial_index = 1, partner_last_grid_index
                radius_weighted_multiplier = scaled_multiplier*radial_grid(radial_index)
                large_exchange_source(radial_index) = large_exchange_source(radial_index) + radius_weighted_multiplier* &
                    current_radial_orbitals%small_components(radial_index,partner_orbital_index)
                small_exchange_source(radial_index) = small_exchange_source(radial_index) - radius_weighted_multiplier* &
                    current_radial_orbitals%large_components(radial_index,partner_orbital_index)
            end do
        end do
        return
    end subroutine apply_lagrange_constraints
end module apply_lagrange_constraints_interface
