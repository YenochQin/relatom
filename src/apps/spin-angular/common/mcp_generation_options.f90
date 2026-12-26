module mcp_generation_options
    use angular_reader, only: angular_coefficient_cutoff => angular_threshold
    implicit none (type, external)

    ! T and Coulomb V contributions must exceed this magnitude to be written.
    public :: angular_coefficient_cutoff
    integer :: angular_log_unit
    integer :: max_coulomb_multipole_rank
    logical :: diagonal_only, use_first_order_restriction
end module mcp_generation_options
