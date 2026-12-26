module orbital_potential_coefficients
    use iso_fortran_env, only: real64
    use angular_potential_replay, only: replay_potential
    use iso_fortran_env, only: int64
    use angular_contractions, only: prepare_group_table
    use angular_solver_input, only: angular_input
    use serial_angular_profile, only: profile_channel
    use solver_profile, only: solver_now, solver_profile_enabled, record_solver_stage
    implicit none (type, external)
    private
    public :: assemble_orbital_potential_coefficients
contains
    subroutine assemble_orbital_potential_coefficients(extended_optimal_level,orbital_index)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index
        real(real64) :: started
        integer(int64) :: stored
        logical :: rebuilt

        started = solver_now()
        call prepare_group_table(extended_optimal_level,orbital_index,.true.,angular_input%file%header%segment_capacity, &
            solver_now,profile_channel,rebuilt,stored)
        if (solver_profile_enabled() .and. rebuilt) call record_solver_stage("contraction_scan",0,orbital_index,0, &
            solver_now()-started,stored,source="density")
        started = solver_now()
        call replay_potential(extended_optimal_level,orbital_index,0,1,solver_now,profile_channel)
        if (solver_profile_enabled()) call record_solver_stage("potential_coefficients",0,orbital_index,0, &
            solver_now()-started,source="orbital")
    end subroutine
end module orbital_potential_coefficients
