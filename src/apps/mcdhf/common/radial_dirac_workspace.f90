module radial_dirac_workspace
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,    only: max_radial_points
    implicit none (type, external)

    ! Module interface
    private :: real64, max_radial_points

    ! Module state
    integer :: trial_orbital_last_grid_index
    real(real64) :: trial_large_component(max_radial_points), trial_small_component(max_radial_points)
    real(real64) :: trial_large_origin_parameter, trial_small_origin_parameter
    real(real64) :: large_radial_source(max_radial_points), small_radial_source(max_radial_points)
    ! Radial-grid corrections for the current trial orbital's large and small equations.
    real(real64) :: large_deferred_correction(max_radial_points), small_deferred_correction(max_radial_points)
end module radial_dirac_workspace
