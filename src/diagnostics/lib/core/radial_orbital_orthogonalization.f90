! Orthogonalize orbitals of equal kappa with Gram-Schmidt, normalize them, and trim their tails.
module radial_orbital_orthogonalization
    implicit none (type, external)

    ! Module interface
    private
    public :: orthogonalize_radial_orbitals
contains
    subroutine orthogonalize_radial_orbitals
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only:  max_orbitals
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: working_tolerance
        use orbital_csf_basis, only: max_orbitals, orbital_count, orbital_kappa, orbital_principal_n, orbital_symmetry_labels
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use orbital_projection_steps, only: project_component,normalize_projection
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: projected_orbital_indices(max_orbitals)
        integer :: orbital_index, orbital_kappa_value, projection_count, combined_last_grid_index, previous_orbital_index, &
            & projection_index
        real(real64) :: projection_overlaps(max_orbitals)
        real(real64) :: tail_cutoff, orbital_overlap
        logical :: projected
        tail_cutoff = 0.01_real64*working_tolerance
        do orbital_index = 2, orbital_count
            orbital_kappa_value = orbital_kappa(orbital_index)
            projection_count = 0

            combined_last_grid_index = orbitals%last_grid_index(orbital_index)
            projected = .false.
            do previous_orbital_index = 1, orbital_index - 1
                if (orbital_kappa(previous_orbital_index) /= orbital_kappa_value) cycle
                projected = .true.
                orbital_overlap = integrate_weighted_radial_overlap(orbital_index,previous_orbital_index,0)
                projection_count = projection_count + 1
                projected_orbital_indices(projection_count) = previous_orbital_index
                projection_overlaps(projection_count) = orbital_overlap
                call project_component(orbital_index,previous_orbital_index,combined_last_grid_index,orbital_overlap)
            end do
            if (projected) call normalize_projection(orbital_index,combined_last_grid_index,tail_cutoff)
            if (.not.(rmcdhf_debug_flags(3) .and. projection_count>0)) cycle

            call ensure_debug_output()
            write (angular_debug_unit, '(5(2x,1es11.3e3," = <",1i2,1a2,"|",1i2,1a2,">"))') &
                (projection_overlaps(projection_index),orbital_principal_n(orbital_index), &
                & orbital_symmetry_labels(orbital_index),orbital_principal_n(projected_orbital_indices(projection_index)), &
                & orbital_symmetry_labels(projected_orbital_indices(projection_index)),projection_index=1,projection_count)
        end do
    end subroutine orthogonalize_radial_orbitals
end module radial_orbital_orthogonalization
