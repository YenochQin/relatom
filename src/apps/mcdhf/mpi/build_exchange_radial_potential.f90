! Form the exchange contribution to the radial equation of the current orbital.
module build_exchange_radial_potential_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_exchange_radial_potential
contains

    subroutine build_exchange_radial_potential(orbital_index)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: orbital_index_radix
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: speed_of_light_au
        use radial_grid_state, only: radial_point_count, radial_grid
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        use scf_radial_potentials, only: large_exchange_source, small_exchange_source
        use scf_iteration_state, only: exchange_coefficient_count, exchange_coefficients, exchange_coefficient_labels
        use radial_quadrature_workspace, only: radial_workspace_b
        use radial_wavefunctions, only: current_radial_orbitals
        use hartree_yz_functions, only: evaluate_hartree_yz_functions
        use radial_ascii_plot, only: plot_radial_orbital_ascii
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index

        ! Local constants

        ! Local declarations
        integer :: radial_grid_index, coefficient_index, packed_coefficient_label, multipole_rank, &
            & first_integral_orbital, second_integral_orbital, &
            source_orbital, complete_output_rows, output_row_count, output_row, first_column_grid_index, &
                & second_column_grid_index, source_orbital_last_grid_index
        real(real64) :: exchange_coefficient, weighted_radial_integral
        ! Debug printout: header
        if (rmcdhf_debug_flags(27) .or. rmcdhf_debug_flags(28)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/," Exchange potential contributions (coefficients will ",&
                &" be divided by C) for ",1i2,1a2," orbital :"/,/)') orbital_principal_n(orbital_index), &
                & orbital_symmetry_labels(orbital_index)
        end if
        ! Clear for accumulation of sums
        large_exchange_source(:radial_point_count) = 0.0_real64
        small_exchange_source(:radial_point_count) = 0.0_real64
        ! Add contributions from exchange terms
        do coefficient_index = 1, exchange_coefficient_count

            ! Unpack the orbital indices and multipole rank.
            packed_coefficient_label = exchange_coefficient_labels(coefficient_index)
            multipole_rank = mod(packed_coefficient_label,orbital_index_radix)
            packed_coefficient_label = packed_coefficient_label/orbital_index_radix
            first_integral_orbital = mod(packed_coefficient_label,orbital_index_radix)
            packed_coefficient_label = packed_coefficient_label/orbital_index_radix
            second_integral_orbital = mod(packed_coefficient_label,orbital_index_radix)
            source_orbital = packed_coefficient_label/orbital_index_radix
            exchange_coefficient = exchange_coefficients(coefficient_index)

            ! Debug printout: composition
            if (rmcdhf_debug_flags(27)) then
                call ensure_debug_output()
                write (angular_debug_unit, '(/,25x,"(",1i2,")"/,1x,es22.14e3,"* Y    (",1i2,1a2,",",1i2,1a2,") ","* P (",&
                    &1i2,1a2,")")') multipole_rank, exchange_coefficient, orbital_principal_n(first_integral_orbital), &
                        & orbital_symmetry_labels(first_integral_orbital), &
                    & orbital_principal_n(second_integral_orbital)&
                    , orbital_symmetry_labels(second_integral_orbital), orbital_principal_n(source_orbital), &
                        & orbital_symmetry_labels(source_orbital)
            end if

            call evaluate_hartree_yz_functions (multipole_rank, first_integral_orbital, second_integral_orbital)
            ! Accumulate contributions
            source_orbital_last_grid_index = current_radial_orbitals%last_grid_index(source_orbital)
            exchange_coefficient = exchange_coefficient/speed_of_light_au
            do radial_grid_index = 1, source_orbital_last_grid_index
                weighted_radial_integral = exchange_coefficient*radial_workspace_b(radial_grid_index)
                large_exchange_source(radial_grid_index) = large_exchange_source(radial_grid_index) + &
                    & weighted_radial_integral*current_radial_orbitals%small_components(radial_grid_index,source_orbital)
                small_exchange_source(radial_grid_index) = small_exchange_source(radial_grid_index) - &
                    & weighted_radial_integral*current_radial_orbitals%large_components(radial_grid_index,source_orbital)
            end do
        end do
        ! Debug printout: potential functions
        if (rmcdhf_debug_flags(28)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/,31x,"(P)",19x,"(Q)",41x,"(P)",19x,"(Q)"/,&
                &2(" --------- r --------- ------ X  (r) -------"," ------ X  (r) -------"))')
            complete_output_rows = radial_point_count/2
            if (2*complete_output_rows == radial_point_count) then
                output_row_count = complete_output_rows
            else
                output_row_count = complete_output_rows + 1
            end if
            do output_row = 1, output_row_count
                first_column_grid_index = output_row
                second_column_grid_index = first_column_grid_index + output_row_count
                if (second_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & large_exchange_source(first_column_grid_index), &
                        small_exchange_source(first_column_grid_index), radial_grid(second_column_grid_index), &
                            & large_exchange_source( &
                        & second_column_grid_index), small_exchange_source(&
                        second_column_grid_index)
                else if (first_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & large_exchange_source(first_column_grid_index), &
                        small_exchange_source(first_column_grid_index)
                end if
            end do
            call plot_radial_orbital_ascii (large_exchange_source, 1.0_real64, small_exchange_source, speed_of_light_au, &
                & radial_point_count)
        end if
        return
        return
    end subroutine build_exchange_radial_potential
end module build_exchange_radial_potential_interface
