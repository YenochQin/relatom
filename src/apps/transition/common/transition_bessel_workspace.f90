module transition_bessel_workspace
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    implicit none (type, external)
    private :: real64, max_radial_points

    real(real64) :: transition_spherical_bessel_values(max_radial_points, 3)
    real(real64) :: cross_component_product_difference(max_radial_points), same_component_product_sum(max_radial_points)
end module transition_bessel_workspace
