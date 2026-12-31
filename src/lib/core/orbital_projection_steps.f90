module orbital_projection_steps
    use iso_fortran_env, only: real64
    use radial_wavefunctions, only: orbitals=>current_radial_orbitals
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap
    implicit none (type, external)
    private
    public :: project_component, normalize_projection
contains
    subroutine project_component(orbital_index,previous_orbital_index,combined_last_grid_index,orbital_overlap)
        integer, intent(in) :: orbital_index,previous_orbital_index
        integer, intent(inout) :: combined_last_grid_index
        real(real64), intent(in) :: orbital_overlap
        integer :: last_radial_index
        ! Project the leading origin coefficient with the same overlap as P and Q.
        orbitals%origin_parameters(orbital_index) = orbitals%origin_parameters(orbital_index) - &
            & orbital_overlap*orbitals%origin_parameters(previous_orbital_index)
        last_radial_index = max(orbitals%last_grid_index(orbital_index),orbitals%last_grid_index(previous_orbital_index))
        combined_last_grid_index = max(combined_last_grid_index,orbitals%last_grid_index(previous_orbital_index))

        orbitals%large_components(:last_radial_index,orbital_index) = orbitals%large_components(:last_radial_index, &
            & orbital_index) - orbital_overlap*orbitals%large_components(:last_radial_index,previous_orbital_index)
        orbitals%small_components(:last_radial_index,orbital_index) = orbitals%small_components(:last_radial_index, &
            & orbital_index) - orbital_overlap*orbitals%small_components(:last_radial_index,previous_orbital_index)
    end subroutine

    subroutine normalize_projection(orbital_index,last,tail_cutoff)
        integer, intent(in) :: orbital_index,last
        real(real64), intent(in) :: tail_cutoff
        integer :: last_radial_index
        real(real64) :: norm_squared,normalization_factor
        last_radial_index = last

        ! Subtracting orbitals can extend the support. Include the full combined range in the norm.
        orbitals%last_grid_index(orbital_index) = last_radial_index
        norm_squared = integrate_weighted_radial_overlap(orbital_index,orbital_index,0)
        normalization_factor = 1.0_real64/sqrt(norm_squared)
        orbitals%origin_parameters(orbital_index) = normalization_factor*orbitals%origin_parameters(orbital_index)
        orbitals%large_components(2:last_radial_index, &
            & orbital_index) = normalization_factor*orbitals%large_components(2:last_radial_index,orbital_index)
        orbitals%small_components(2:last_radial_index, &
            & orbital_index) = normalization_factor*orbitals%small_components(2:last_radial_index,orbital_index)
        do while (last_radial_index >= 1)
            if (.not.(abs(orbitals%large_components(last_radial_index,orbital_index)) < tail_cutoff)) then
                orbitals%last_grid_index(orbital_index) = last_radial_index
                exit
            end if
            orbitals%large_components(last_radial_index,orbital_index) = 0.0_real64
            orbitals%small_components(last_radial_index,orbital_index) = 0.0_real64
            last_radial_index = last_radial_index - 1
        end do
    end subroutine
end module orbital_projection_steps
