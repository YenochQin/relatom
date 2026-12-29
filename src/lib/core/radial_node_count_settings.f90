! Stores the radial node-counting threshold and diagnostic output settings.
module radial_node_count_settings
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    real(real64), parameter :: node_extremum_cutoff = 0.05_real64
    real(real64) :: relative_extremum_cutoff
    integer :: node_count_trace_orbital_index = 0
    ! The current rank is zero in serial. Only rank zero writes the node trace.
    integer :: node_count_trace_rank = 0
end module radial_node_count_settings
