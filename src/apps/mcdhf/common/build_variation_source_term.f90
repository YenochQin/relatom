! Build the source term used to update the radial solution when its energy changes.
module build_variation_source_term_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_variation_source_term
contains

    subroutine build_variation_source_term(orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use relativistic_parameters, only: relativity
        use radial_grid_state, only: radial_point_count, radial_grid_derivative, transformed_grid_step
        use radial_dirac_workspace, only: large_radial_source, small_radial_source
        use radial_wavefunctions, only: current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        integer  :: orbital_index

        ! Local declarations
        integer :: radial_index
        real(real64) :: hhc

        hhc = 0.5_real64*transformed_grid_step/relativity%speed_of_light_au
        ! Form the energy-variation source from the continuous trial spinor.
        do radial_index = 1, radial_point_count
            large_radial_source(radial_index) = -current_radial_orbitals%small_components(radial_index,orbital_index)*hhc* &
                radial_grid_derivative(radial_index)
            small_radial_source(radial_index) = current_radial_orbitals%large_components(radial_index,orbital_index)*hhc* &
                radial_grid_derivative(radial_index)
        end do
        ! Combine adjacent samples through the penultimate point.
        large_radial_source(:radial_point_count-1) = large_radial_source(2:radial_point_count) + &
            large_radial_source(:radial_point_count-1)
        small_radial_source(:radial_point_count-1) = small_radial_source(2:radial_point_count) + &
            small_radial_source(:radial_point_count-1)
        return
    end subroutine build_variation_source_term
end module build_variation_source_term_interface
