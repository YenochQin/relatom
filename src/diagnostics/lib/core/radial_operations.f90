module radial_operations
    use iso_fortran_env, only: real64
    use debug_output_settings, only: angular_debug_unit,ensure_debug_output,general_debug_flags,rmcdhf_debug_flags
    use physical_constants, only: compute_physical_constants=>initialize_physical_constants
    use radial_grid_setup, only: compute_radial_grid_setup=>initialize_radial_grid
    use nuclear_coulomb_potential, only: compute_nuclear_coulomb_potential=>calculate_nuclear_coulomb_potential
    use one_electron_radial_integral, only: compute_one_electron_radial_integral=>integrate_one_electron_radial
    use slater_radial_integral, only: compute_slater_radial_integral=>calculate_slater_radial_integral
    implicit none (type, external)
    private
    public :: initialize_physical_constants, initialize_radial_grid
    public :: calculate_nuclear_coulomb_potential, integrate_one_electron_radial, calculate_slater_radial_integral
contains
    subroutine initialize_physical_constants()
        use physical_constants, only: reference_bohr_radius_cm,inverse_fine_structure_constant, &
            reference_speed_of_light_cm_per_s,electron_charge_esu,electron_mass_g,reference_electron_mass_u, &
            reference_proton_mass_u,reduced_planck_constant_erg_s,rydberg_energy_ev,rydberg_wavenumber_cm
        call compute_physical_constants()
        if (general_debug_flags(2)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A)') "Reference physical constants"
            write (angular_debug_unit, '(A,ES20.12E3,1X,A)') &
                "reference_bohr_radius_cm = ", reference_bohr_radius_cm, "centimeters", &
                "inverse_fine_structure_constant = ", inverse_fine_structure_constant, "dimensionless", &
                "reference_speed_of_light_cm_per_s = ", reference_speed_of_light_cm_per_s, "centimeters per second", &
                "electron_charge_esu = ", electron_charge_esu, "electrostatic units", &
                "electron_mass_g = ", electron_mass_g, "grams", &
                "reference_electron_mass_u = ", reference_electron_mass_u, "unified atomic mass units", &
                "reference_proton_mass_u = ", reference_proton_mass_u, "unified atomic mass units", &
                "reduced_planck_constant_erg_s = ", reduced_planck_constant_erg_s, "erg seconds", &
                "rydberg_energy_ev = ", rydberg_energy_ev, "electronvolts", &
                "rydberg_wavenumber_cm = ", rydberg_wavenumber_cm, "inverse centimeters"
        end if
    end subroutine

    subroutine initialize_radial_grid()
        use radial_grid_state, only: radial_point_count,radial_grid,radial_grid_derivative,radial_derivative_over_radius
        integer :: half_grid_point_count,debug_row_count,debug_row_index,left_grid_index,right_grid_index
        call compute_radial_grid_setup()
        if (rmcdhf_debug_flags(1)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A)') "Radial grid and derivatives with respect to the transformed coordinate"
            write (angular_debug_unit, '(2(1X,A19,1X,A22,1X,A29))') &
                "radial_grid", "radial_grid_derivative", "radial_derivative_over_radius", &
                "radial_grid", "radial_grid_derivative", "radial_derivative_over_radius"
            half_grid_point_count = radial_point_count/2
            if (2*half_grid_point_count == radial_point_count) then
                debug_row_count = half_grid_point_count
            else
                debug_row_count = half_grid_point_count + 1
            end if
            do debug_row_index = 1, debug_row_count
                left_grid_index = debug_row_index
                right_grid_index = left_grid_index + debug_row_count
                if (right_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(2(1x,es20.12e3,1x,es22.12e3,1x,es29.12e3))') &
                        radial_grid(left_grid_index), radial_grid_derivative(left_grid_index), &
                        & radial_derivative_over_radius(left_grid_index), radial_grid(right_grid_index), &
                        & radial_grid_derivative(right_grid_index), &
                        radial_derivative_over_radius(right_grid_index)
                else if (left_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(2(1x,es20.12e3,1x,es22.12e3,1x,es29.12e3))') &
                        radial_grid(left_grid_index), radial_grid_derivative(left_grid_index), &
                        & radial_derivative_over_radius(left_grid_index)
                end if
            end do
        end if
    end subroutine

    subroutine calculate_nuclear_coulomb_potential()
        use radial_grid_state, only: radial_point_count,radial_grid
        use nuclear_potential_state, only: negative_radius_times_potential
        integer :: points_per_column,table_row_count,table_row,first_column_index,second_column_index,third_column_index
        call compute_nuclear_coulomb_potential()
        if (rmcdhf_debug_flags(2)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,A)') "Nuclear Coulomb potential on the radial grid"
            write (angular_debug_unit, '(3(1X,A19,1X,A31))') "radial_grid", "negative_radius_times_potential", &
                "radial_grid", "negative_radius_times_potential", "radial_grid", "negative_radius_times_potential"
            points_per_column = radial_point_count/3
            if (3*points_per_column == radial_point_count) then
                table_row_count = points_per_column
            else
                table_row_count = points_per_column + 1
            end if
            do table_row = 1, table_row_count
                first_column_index = table_row
                second_column_index = first_column_index + table_row_count
                third_column_index = second_column_index + table_row_count
                if (third_column_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(3(1x,es20.12e3,1x,es31.12e3))') &
                        radial_grid(first_column_index), negative_radius_times_potential(first_column_index), &
                        & radial_grid(second_column_index), &
                        & negative_radius_times_potential(second_column_index), radial_grid(third_column_index), &
                        & negative_radius_times_potential(third_column_index&
                        )
                else if (second_column_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(3(1x,es20.12e3,1x,es31.12e3))') &
                        radial_grid(first_column_index), negative_radius_times_potential(first_column_index), &
                        & radial_grid(second_column_index), &
                        & negative_radius_times_potential(second_column_index)
                else
                    call ensure_debug_output()
                    write (angular_debug_unit, '(3(1x,es20.12e3,1x,es31.12e3))') &
                        radial_grid(first_column_index), negative_radius_times_potential(first_column_index)
                end if
            end do
        end if
    end subroutine

    real(real64) function integrate_one_electron_radial(bra_orbital,ket_orbital,potential_mode)
        use orbital_csf_basis, only: orbital_principal_n,orbital_symmetry_labels
        integer, intent(in) :: bra_orbital,ket_orbital,potential_mode
        integrate_one_electron_radial=compute_one_electron_radial_integral(bra_orbital,ket_orbital,potential_mode)
        if (potential_mode==0 .and. rmcdhf_debug_flags(4)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/," I (",1i2,1a2,",",1i2,1a2,") = ",es20.12e3,/)') &
                orbital_principal_n(bra_orbital), &
                & orbital_symmetry_labels(bra_orbital), &
                & orbital_principal_n(ket_orbital), orbital_symmetry_labels(ket_orbital), &
                integrate_one_electron_radial
        end if
        if (potential_mode/=0 .and. rmcdhf_debug_flags(5)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/," K (",1i2,1a2,",",1i2,1a2,") = ",es20.12e3,/)') &
                orbital_principal_n(bra_orbital), &
                & orbital_symmetry_labels(bra_orbital), &
                & orbital_principal_n(ket_orbital), orbital_symmetry_labels(ket_orbital), &
                integrate_one_electron_radial
        end if
    end function

    real(real64) function calculate_slater_radial_integral(orbital_a,orbital_b,orbital_c,orbital_d,tensor_rank)
        use orbital_csf_basis, only: orbital_principal_n,orbital_symmetry_labels
        integer, intent(in) :: orbital_a,orbital_b,orbital_c,orbital_d,tensor_rank
        calculate_slater_radial_integral=compute_slater_radial_integral(orbital_a,orbital_b,orbital_c,orbital_d,tensor_rank)
        if (rmcdhf_debug_flags(10)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,"  (",1i1,")",/," R   (",1i2,1a2,",",1i2,1a2,";",1i2,1a2,",",1i2,1a2,") ","= ",&
                &es20.12e3)') tensor_rank, orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), &
                & orbital_principal_n(orbital_b), &
                & orbital_symmetry_labels(orbital_b), orbital_principal_n(orbital_c)&
                , orbital_symmetry_labels(orbital_c), orbital_principal_n(orbital_d), orbital_symmetry_labels(orbital_d), &
                    & calculate_slater_radial_integral
        end if
    end function
end module radial_operations
