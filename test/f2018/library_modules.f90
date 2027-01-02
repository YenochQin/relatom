! Check the fixed constants and the radial node counter's public interface.
program library_modules
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use grasp_parameters, only: max_radial_points
    use atomic_calculation_state, only: working_tolerance
    use radial_node_count_settings, only: relative_extremum_cutoff
    use radial_node_count, only: count_radial_nodes
    implicit none (type, external)

    procedure(count_radial_nodes), pointer :: count_nodes

    call check_constants()
    count_nodes => count_radial_nodes
    if (.not. associated(count_nodes, count_radial_nodes)) error stop "Radial node count procedure association"
    call check_count(count_nodes)
contains
    subroutine check_constants()
        use mathematical_constants, only: pi, two_pi, four_pi, pi_squared
        use physical_constants, only: inverse_fine_structure_constant, fine_structure_constant, vacuum_speed_of_light_au, &
            electron_magnetic_anomaly, bohr_radius_cm, speed_of_light_cm_per_s, electron_charge_esu, electron_mass_g, &
            electron_mass_u, proton_mass_u, reduced_planck_constant_erg_s, rydberg_energy_ev, rydberg_wavenumber_cm
        use atomic_unit_conversions, only: hartree_to_ev, hartree_to_wavenumber_cm, hartree_to_hz, hartree_to_mhz, &
            einstein_a_au_to_si, einstein_b_au_to_si, femtometer_to_bohr, bohr_to_fm, bohr_volume_fm3, &
            barn_to_bohr_squared, nuclear_magneton_au, angstrom_per_cm, mhz_per_ghz, hz_to_mhz, hz_to_ghz, &
            mass_u_to_electron_masses, mass_shift_au_to_hz_u, nuclear_moment_to_au

        ! The parameter array also checks availability before the first initialization.
        real(real64), parameter :: fixed(*) = [pi, two_pi, four_pi, pi_squared, inverse_fine_structure_constant, &
            fine_structure_constant, vacuum_speed_of_light_au, electron_magnetic_anomaly, bohr_radius_cm, &
            speed_of_light_cm_per_s, electron_charge_esu, electron_mass_g, electron_mass_u, proton_mass_u, &
            reduced_planck_constant_erg_s, rydberg_energy_ev, rydberg_wavenumber_cm]
        ! Independent binary64 references from the corrected B0 and its original expressions.
        integer(int64), parameter :: expected(size(fixed)) = [ &
            int(z'400921FB54442D18',int64), int(z'401921FB54442D18',int64), int(z'402921FB54442D18',int64), &
            int(z'4023BD3CC9BE45DE',int64), int(z'40612126E7AA960E',int64), int(z'3F7DE3D429EB0367',int64), &
            int(z'40612126E7AA960E',int64), int(z'3F530164840E171A',int64), int(z'3E36BA5D6E34B092',int64), &
            int(z'421BEB9BF3A00000',int64), int(z'3E0080F189ED2E72',int64), int(z'3A520B01974EAFE7',int64), &
            int(z'3F41F9D26264B4BE',int64), int(z'3FF01DCDEDB46966',int64), int(z'3A54E350760804C5',int64), &
            int(z'402B361D64E22444',int64), int(z'40FACA950D0BCC67',int64)]
        real(real64), parameter :: scales(*) = [hartree_to_ev, hartree_to_wavenumber_cm, einstein_a_au_to_si, &
            einstein_b_au_to_si, femtometer_to_bohr, bohr_to_fm, bohr_volume_fm3, hartree_to_hz, hartree_to_mhz, &
            barn_to_bohr_squared, nuclear_magneton_au, angstrom_per_cm, mhz_per_ghz, hz_to_mhz, hz_to_ghz]
        integer(int64), parameter :: conversions(size(scales)) = [ &
            int(z'403B361D64E22444',int64), int(z'410ACA950D0BCC67',int64), int(z'43625BF85235FD6C',int64), &
            int(z'44093172094DAB74',int64), int(z'3EF3D0B1E7B87111',int64), int(z'40E9D6B712FB19E7',int64), &
            int(z'42E0D8BE2274F0DC',int64), int(z'433760300AD40B11',int64), int(z'41F882E0250B5DDE',int64), &
            int(z'3E632C08BCAF7854',int64), int(z'3EC0AB54EF6B26F9',int64), int(z'4197D78400000000',int64), &
            int(z'408F400000000000',int64), int(z'3EB0C6F7A0B5ED8D',int64), int(z'3E112E0BE826D695',int64)]
        real(real64), parameter :: sample = 1.23456789_real64

        if (any(transfer(fixed,expected) /= expected)) error stop "fixed constant bits"
        if (any(transfer(scales,conversions) /= conversions)) error stop "conversion bits"
        if (transfer(mass_u_to_electron_masses(sample),0_int64) /= int(z'40A194F58D189F74',int64)) error stop "mass"
        if (transfer(mass_shift_au_to_hz_u(sample),0_int64) /= int(z'4290361D35633BE9',int64)) error stop "mass shift"
        if (transfer(nuclear_moment_to_au(sample),0_int64) /= int(z'3EC4944F8FE4B34D',int64)) error stop "moment"
    end subroutine check_constants

    subroutine check_count(entry)
        procedure(count_radial_nodes) :: entry
        real(real64) :: radial_values(max_radial_points), first_sign
        integer :: node_count

        radial_values = 0.0_real64
        radial_values(:3) = [1.0_real64, -1.0_real64, 1.0_real64]
        working_tolerance = 1.0e-10_real64
        relative_extremum_cutoff = 0.1_real64
        call entry(radial_values=radial_values, last_radial_index=3, node_count=node_count, &
            first_extremum_sign=first_sign)
        if (node_count /= 2 .or. first_sign /= 1.0_real64) error stop "Radial node count keyword call"
    end subroutine check_count

end program library_modules
