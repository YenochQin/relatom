! Stores the radial node-counting threshold used by radial integration.
module radial_node_count_settings
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    real(real64), parameter :: node_extremum_cutoff = 0.05_real64
    real(real64) :: relative_extremum_cutoff
end module radial_node_count_settings
