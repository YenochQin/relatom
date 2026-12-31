! Restore the CI calculation controls and radial state from the restart file.
module read_ci_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_restart
contains

    subroutine read_ci_restart
        use hamiltonian_correction_flags, only: estimate_self_energy
        use ci_restart_units, only: restart_matrix_unit
        use application_config, only: cfg_flag, config_error
        use rci_restart_records, only: read_rci_restart_header
        use, intrinsic :: iso_fortran_env, only: output_unit
        implicit none (type, external)

        write (output_unit, "(a)") "Reading CI restart data"
        call read_rci_restart_header(restart_matrix_unit)
        if (cfg_flag("self_energy") .neqv. estimate_self_energy) &
            call config_error("self_energy","restart setting differs from saved matrix")
    end subroutine read_ci_restart
end module read_ci_restart_interface
