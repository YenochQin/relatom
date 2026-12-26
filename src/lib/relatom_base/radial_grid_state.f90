! Stores the current radial grid and its active point count within the shared workspace capacity.
module radial_grid_state
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,   only: radial_workspace_capacity
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! The active point count includes the origin. Grid construction fills ten additional workspace points.
    integer :: radial_point_count
    ! Points are uniform in the dimensionless t. The arrays store r(t) and dr/dt in Bohr,
    ! then the dimensionless ratio (dr/dt)/r, set to zero at the origin.
    real(real64) :: radial_grid(radial_workspace_capacity), radial_grid_derivative(radial_workspace_capacity), &
        radial_derivative_over_radius(radial_workspace_capacity)
    ! The scale and asymptotic spacing are in Bohr. A zero asymptotic step selects the exponential grid.
    real(real64) :: radial_grid_scale, transformed_grid_step, asymptotic_grid_step
end module radial_grid_state
