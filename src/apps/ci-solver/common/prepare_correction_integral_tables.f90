! One lifetime per pass, shared by every symmetry block.
module prepare_correction_integral_tables_interface
    use radial_grid_factors, only: release_radial_grid_factors
    implicit none (type, external)
    private
    public :: reset_ci_tables, prepare_ci_contraction, release_ci_tables
contains
    subroutine reset_ci_tables()
        use breit_integral_tables, only: release_breit_tables
        use ci_assembly_counts, only: local_counts
        use coulomb_integral_table, only: first_coulomb_integral_lookup, coulomb_integral_count, coulomb_integral_capacity
        use kinetic_energy_integral_table, only: first_kinetic_integral_lookup, kinetic_integral_count, kinetic_integral_capacity
        use vinti_integral_table, only: first_vinti_lookup, vinti_integral_count, vinti_integral_capacity
        use vacuum_polarization_integral_table, only: first_vacuum_polarization_lookup, vacuum_polarization_integral_count, &
            vacuum_polarization_integral_capacity

        ! Reset before any pretabulation or future restore, never at block entry.
        call release_radial_grid_factors()
        call release_breit_tables()
        call clear_one_body_tables()
        local_counts = 0
        first_coulomb_integral_lookup = .true.
        first_kinetic_integral_lookup = .true.
        first_vinti_lookup = .true.
        first_vacuum_polarization_lookup = .true.
        coulomb_integral_count = 0
        kinetic_integral_count = 0
        vinti_integral_count = 0
        vacuum_polarization_integral_count = 0
        coulomb_integral_capacity = 0
        kinetic_integral_capacity = 0
        vinti_integral_capacity = 0
        vacuum_polarization_integral_capacity = 0
    end subroutine

    subroutine prepare_ci_contraction()
        use breit_integral_tables, only: reset_breit_workspace

        call release_radial_grid_factors()
        call reset_breit_workspace()
        call build_target_polarization()
    end subroutine

    subroutine build_target_polarization()
        use hamiltonian_correction_flags, only: include_vacuum_polarization
        use radial_grid_state, only: radial_point_count, radial_grid_derivative
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: radial_workspace_b
        use build_nuclear_charge_distribution_interface, only: build_nuclear_charge_distribution
        use build_vacuum_polarization_interface, only: build_vacuum_polarization

        if (.not.include_vacuum_polarization) return
        call build_nuclear_charge_distribution
        call build_vacuum_polarization
        zdist(2:radial_point_count) = radial_workspace_b(2:radial_point_count)*radial_grid_derivative(2:radial_point_count)
    end subroutine

    subroutine clear_one_body_tables()
        use coulomb_integral_table, only: coulomb_integral_indices, coulomb_integral_values
        use kinetic_energy_integral_table, only: kinetic_integral_indices, kinetic_integral_values
        use vinti_integral_table, only: vinti_integral_indices, vinti_integral_values
        use vacuum_polarization_integral_table, only: vacuum_polarization_integral_indices, vacuum_polarization_integral_values

        if (allocated(coulomb_integral_indices)) deallocate(coulomb_integral_indices,coulomb_integral_values)
        if (allocated(kinetic_integral_indices)) deallocate(kinetic_integral_indices,kinetic_integral_values)
        if (allocated(vinti_integral_indices)) deallocate(vinti_integral_indices,vinti_integral_values)
        if (allocated(vacuum_polarization_integral_indices)) &
            deallocate(vacuum_polarization_integral_indices,vacuum_polarization_integral_values)
    end subroutine

    subroutine release_ci_tables()
        use distributed_slater_integrals, only: local_slater_integral_indices, local_slater_integral_values
        use breit_integral_tables, only: release_breit_tables

        call release_radial_grid_factors()
        if (associated(local_slater_integral_values)) deallocate(local_slater_integral_values)
        if (associated(local_slater_integral_indices)) deallocate(local_slater_integral_indices)
        call clear_one_body_tables()
        call release_breit_tables()
    end subroutine
end module prepare_correction_integral_tables_interface
