module radial_potential_terms
    use iso_fortran_env, only: real64
    use grasp_parameters, only: orbital_index_radix
    use relativistic_parameters, only: relativity
    use radial_grid_state, only: radial_point_count
    use nuclear_potential_state, only: negative_radius_times_potential
    use radial_potential, only: orbital_y_potential
    use scf_radial_potentials, only: large_exchange_source,small_exchange_source
    use scf_iteration_state, only: y_potential_coefficient_count, y_potential_coefficients, y_potential_coefficient_labels
    use scf_iteration_state, only: exchange_coefficient_count, exchange_coefficients, exchange_coefficient_labels
    use radial_quadrature_workspace, only: radial_workspace_b
    use radial_wavefunctions, only: current_radial_orbitals
    use hartree_yz_functions, only: evaluate_hartree_yz_functions
    implicit none (type, external)
    private
    public :: build_direct_field,build_exchange_field,direct_term,exchange_term
contains
    subroutine direct_term(coefficient_index,multipole_rank,first_integral_orbital,second_integral_orbital,direct_coefficient)
        integer, intent(in) :: coefficient_index
        integer, intent(out) :: multipole_rank,first_integral_orbital,second_integral_orbital
        real(real64), intent(out) :: direct_coefficient
        integer :: packed_coefficient_label
        packed_coefficient_label = y_potential_coefficient_labels(coefficient_index)
        multipole_rank = mod(packed_coefficient_label,orbital_index_radix)
        packed_coefficient_label = packed_coefficient_label/orbital_index_radix
        first_integral_orbital = mod(packed_coefficient_label,orbital_index_radix)
        second_integral_orbital = packed_coefficient_label/orbital_index_radix
        direct_coefficient = y_potential_coefficients(coefficient_index)
    end subroutine

    subroutine exchange_term(coefficient_index,multipole_rank,first_integral_orbital,second_integral_orbital, &
            source_orbital,exchange_coefficient)
        integer, intent(in) :: coefficient_index
        integer, intent(out) :: multipole_rank,first_integral_orbital,second_integral_orbital,source_orbital
        real(real64), intent(out) :: exchange_coefficient
        integer :: packed_coefficient_label
        packed_coefficient_label = exchange_coefficient_labels(coefficient_index)
        multipole_rank = mod(packed_coefficient_label,orbital_index_radix)
        packed_coefficient_label = packed_coefficient_label/orbital_index_radix
        first_integral_orbital = mod(packed_coefficient_label,orbital_index_radix)
        packed_coefficient_label = packed_coefficient_label/orbital_index_radix
        second_integral_orbital = mod(packed_coefficient_label,orbital_index_radix)
        source_orbital = packed_coefficient_label/orbital_index_radix
        exchange_coefficient = exchange_coefficients(coefficient_index)
    end subroutine

    subroutine build_direct_field(ranks)
        integer, intent(in) :: ranks
        integer :: coefficient_index,multipole_rank,first_integral_orbital,second_integral_orbital
        real(real64) :: direct_coefficient
        orbital_y_potential(:radial_point_count)=negative_radius_times_potential(:radial_point_count)/ranks
        do coefficient_index=1,y_potential_coefficient_count
            call direct_term(coefficient_index,multipole_rank,first_integral_orbital,second_integral_orbital,direct_coefficient)
            call evaluate_hartree_yz_functions (multipole_rank, first_integral_orbital, &
                & second_integral_orbital)                ! Accumulate contributions
            orbital_y_potential(:radial_point_count) = orbital_y_potential(:radial_point_count) - &
                direct_coefficient*radial_workspace_b(:radial_point_count)
        end do
    end subroutine

    subroutine build_exchange_field(local_support)
        logical, intent(in) :: local_support
        integer :: coefficient_index,multipole_rank,first_integral_orbital,second_integral_orbital,source_orbital
        integer :: radial_index, last
        real(real64) :: exchange_coefficient, weighted_radial_integral
        large_exchange_source(:radial_point_count) = 0.0_real64
        small_exchange_source(:radial_point_count) = 0.0_real64
        ! Add contributions from exchange terms
        do coefficient_index = 1, exchange_coefficient_count
            call exchange_term(coefficient_index,multipole_rank,first_integral_orbital,second_integral_orbital, &
                source_orbital,exchange_coefficient)
            last = radial_point_count
            if (local_support) last=current_radial_orbitals%last_grid_index(source_orbital)
            call evaluate_hartree_yz_functions (multipole_rank, first_integral_orbital, second_integral_orbital)
            ! Accumulate contributions
            exchange_coefficient = exchange_coefficient/relativity%speed_of_light_au
            do radial_index = 1, last
                weighted_radial_integral = exchange_coefficient*radial_workspace_b(radial_index)
                large_exchange_source(radial_index) = large_exchange_source(radial_index) + &
                    weighted_radial_integral*current_radial_orbitals%small_components(radial_index,source_orbital)
                small_exchange_source(radial_index) = small_exchange_source(radial_index) - &
                    weighted_radial_integral*current_radial_orbitals%large_components(radial_index,source_orbital)
            end do
        end do
    end subroutine
end module radial_potential_terms
