! Cold-start corrections are identical for serial and distributed CI.
module ci_config
    use application_config, only: cfg_flag, cfg_int, cfg_real
    implicit none (type,external)
    private
    public :: apply_ci_corrections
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
end module ci_config
