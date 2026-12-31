! Check actual worker values after distribution, without opening a matrix.
program config_ci_probe
    use iso_fortran_env, only: real64
    use mpi_f08, only: mpi_init, mpi_finalize, mpi_success
    use mpi_application_config, only: load_mpi_config
    use application_config, only: cfg_text, cfg_item, cfg_flag, config_error
    use ci_config, only: apply_ci_corrections
    use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, &
        include_specific_mass_shift, include_transverse_interaction, include_vacuum_polarization
    use breit_frequency_scale, only: transverse_photon_frequency_scale
    use qed_orbital_cutoffs, only: self_energy_max_principal_n
    implicit none (type,external)
    integer :: status

    call mpi_init(status)
    if (status/=mpi_success) error stop "MPI init"
    call load_mpi_config("ci-solver")
    if (cfg_text("conf")/="as2") call config_error("conf","wrong state")
    if (cfg_text(cfg_item("levels_by_block",1))/="1-2,5" .or. cfg_text(cfg_item("levels_by_block",2))/="2") &
        call config_error("levels_by_block","wrong order")
    if (cfg_flag("restart") .or. .not.cfg_flag("save_matrix_source")) call config_error("restart","wrong branch")
    call apply_ci_corrections()
    if (.not.include_transverse_interaction .or. &
        abs(transverse_photon_frequency_scale-1.0e-6_real64)>0.0_real64) call config_error("breit","frequency scale")
    if (.not.include_vacuum_polarization .or. include_normal_mass_shift .or. include_specific_mass_shift) &
        call config_error("vacuum_polarization","correction flags")
    if (.not.estimate_self_energy .or. self_energy_max_principal_n/=3) call config_error("self_energy","cutoff")
    call mpi_finalize(status)
    if (status/=mpi_success) error stop "MPI finalize"
end program
