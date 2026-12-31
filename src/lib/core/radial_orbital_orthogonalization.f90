! Orthogonalize orbitals of equal kappa with Gram-Schmidt, normalize them, and trim their tails.
module radial_orbital_orthogonalization
    implicit none (type, external)

    ! Module interface
    private
    public :: orthogonalize_radial_orbitals
contains
    subroutine orthogonalize_radial_orbitals
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: working_tolerance
        use orbital_csf_basis, only: orbital_count, orbital_kappa
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use orbital_projection_steps, only: project_component,normalize_projection
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: orbital_index, orbital_kappa_value, combined_last_grid_index, previous_orbital_index
        real(real64) :: tail_cutoff, orbital_overlap
        logical :: projected
        tail_cutoff = 0.01_real64*working_tolerance
        do orbital_index = 2, orbital_count
            orbital_kappa_value = orbital_kappa(orbital_index)

            combined_last_grid_index = orbitals%last_grid_index(orbital_index)
            projected = .false.
            do previous_orbital_index = 1, orbital_index - 1
                if (orbital_kappa(previous_orbital_index) /= orbital_kappa_value) cycle
                projected = .true.
                orbital_overlap = integrate_weighted_radial_overlap(orbital_index,previous_orbital_index,0)
                call project_component(orbital_index,previous_orbital_index,combined_last_grid_index,orbital_overlap)
            end do
            if (projected) call normalize_projection(orbital_index,combined_last_grid_index,tail_cutoff)
        end do
    end subroutine orthogonalize_radial_orbitals
end module radial_orbital_orthogonalization
