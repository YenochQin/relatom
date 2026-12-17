! Assemble the radial potentials needed to update one orbital in the SCF iteration.
module build_orbital_potential_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_orbital_potential
contains

    subroutine build_orbital_potential(extended_optimal_level, orbital_index, radial_point_count)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use serial_mpi_context, only: mpi_process_count
        use solver_profile, only: solver_now, record_solver_stage, solver_profile_enabled

        ! Procedure interfaces
        use orbital_potential_coefficients, only: assemble_orbital_potential_coefficients
        use build_direct_radial_potential_interface, only: build_direct_radial_potential
        use build_exchange_radial_potential_interface, only: build_exchange_radial_potential
        use apply_lagrange_constraints_interface, only: apply_lagrange_constraints
        use apply_off_diagonal_integrals_interface, only: apply_off_diagonal_integrals
        implicit none (type, external)

        ! Arguments
        integer  :: orbital_index
        integer  :: radial_point_count
        logical  :: extended_optimal_level
        real(real64) :: stage_started

        stage_started = solver_now()
        call assemble_orbital_potential_coefficients (extended_optimal_level, orbital_index)
        if (solver_profile_enabled()) call record_solver_stage("potential_coefficients", 0, orbital_index, 0, &
            solver_now()-stage_started, source="orbital")
        stage_started = solver_now()
        call build_direct_radial_potential (orbital_index)
        if (solver_profile_enabled()) call record_solver_stage("radial_direct_potential", 0, orbital_index, 0, &
            solver_now()-stage_started, source="orbital")
        stage_started = solver_now()
        call build_exchange_radial_potential (orbital_index)
        if (solver_profile_enabled()) call record_solver_stage("radial_exchange_potential", 0, orbital_index, 0, &
            solver_now()-stage_started, source="orbital")
        stage_started = solver_now()
        call apply_lagrange_constraints (orbital_index, mpi_process_count)
        call apply_off_diagonal_integrals
        if (solver_profile_enabled()) call record_solver_stage("potential_constraints", 0, orbital_index, 0, &
            solver_now()-stage_started, source="orbital")

        return
    end subroutine build_orbital_potential
end module build_orbital_potential_interface
