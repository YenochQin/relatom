! Restore the CI calculation controls and radial state from the restart file.
module read_ci_restart_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_restart
contains

    subroutine read_ci_restart
        use calculation_file_units, only: calculation_log_unit
        use hamiltonian_correction_flags, only: estimate_self_energy
        use ci_restart_units, only: restart_matrix_unit
        use yes_no_input, only: read_yes_no
        use rci_restart_records, only: read_rci_restart_header
        use input_error_handling, only: fail_input_io
        use, intrinsic :: iso_fortran_env, only: output_unit
        implicit none (type, external)

        logical :: requested_self_energy_setting
        write (output_unit, "(a)") "Reading CI restart data"
        call read_rci_restart_header(restart_matrix_unit)
        requested_self_energy_setting = read_yes_no( &
            "Estimate contributions from the self-energy? (must match the saved matrix) (y/n)")
        if (requested_self_energy_setting .neqv. estimate_self_energy) call fail_input_io(0, restart_matrix_unit, &
            "RCI restart self-energy setting differs from the saved matrix. Start a new RCI calculation.")
        if (estimate_self_energy) then
            write(calculation_log_unit,"(a)") "y            ! Estimate contributions from the self-energy?"
        else
            write(calculation_log_unit,"(a)") "n            ! Estimate contributions from the self-energy?"
        end if

    end subroutine read_ci_restart
end module read_ci_restart_interface
