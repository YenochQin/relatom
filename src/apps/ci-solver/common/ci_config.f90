! Cold-start corrections are identical for serial and distributed CI.
module ci_config
    use application_config, only: cfg_flag, cfg_int, cfg_real
    implicit none (type,external)
    private
    public :: apply_ci_corrections, resolve_ci_mass
contains
    subroutine apply_ci_corrections()
        use iso_fortran_env, only: real64
        use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, &
            include_specific_mass_shift, include_transverse_interaction, include_vacuum_polarization
        use breit_frequency_scale, only: transverse_photon_frequency_scale
        use qed_orbital_cutoffs, only: self_energy_max_principal_n

        include_transverse_interaction = cfg_flag("breit")
        transverse_photon_frequency_scale = cfg_real("transverse_photon_frequency_scale",1.0_real64)
        include_vacuum_polarization = cfg_flag("vacuum_polarization")
        include_normal_mass_shift = cfg_flag("normal_mass_shift")
        include_specific_mass_shift = cfg_flag("specific_mass_shift")
        estimate_self_energy = cfg_flag("self_energy")
        self_energy_max_principal_n = cfg_int("self_energy_max_n",-1)
    end subroutine

    ! Resolve once, before the header, reuse digest and reports. For a restart
    ! the saved flags, not the current TOML, describe the assembled rows.
    subroutine resolve_ci_mass(is_restart, inverse_mass)
        use iso_fortran_env, only: real64
        use ieee_arithmetic, only: ieee_is_finite
        use application_config, only: record_config, config_error
        use atomic_calculation_state, only: mass => nuclear_mass_in_electron_masses
        use hamiltonian_correction_flags, only: nms => include_normal_mass_shift, sms => include_specific_mass_shift
        logical, intent(in) :: is_restart
        real(real64), intent(out) :: inverse_mass

        if (.not.ieee_is_finite(mass)) call config_error("nuclear_mass","nonfinite nuclear mass")
        ! The original configuration fields retain the requested values.
        inverse_mass = 0.0_real64
        if (mass <= 0.0_real64) then
            if (is_restart .and. (nms.or.sms)) &
                call config_error("restart","saved mass shifts require positive nuclear mass; use a cold run")
            nms = .false.
            sms = .false.
        else if (nms.or.sms) then
            if (mass <= 1.0_real64/huge(mass)) call config_error("nuclear_mass","inverse mass exceeds binary64")
            inverse_mass = 1.0_real64/mass
        end if
        if (.not.is_restart) then
            call record_config("effective_normal_mass_shift",nms)
            call record_config("effective_specific_mass_shift",sms)
        end if
    end subroutine
end module ci_config
