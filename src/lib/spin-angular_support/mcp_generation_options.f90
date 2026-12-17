module mcp_generation_options
    use angular_reader, only: angular_coefficient_cutoff => angular_threshold
    implicit none (type, external)

    ! T and Coulomb V contributions must exceed this magnitude to be written.
    public :: angular_coefficient_cutoff
    integer :: max_coulomb_multipole_rank
    logical :: diagonal_only, use_first_order_restriction
    ! Logical channels index the output and temporary unit arrays. Use 30 for the sparsity
    ! structure, 31 for T and 32+k for V of rank k. MPI combines them into one shard per rank.
    integer, allocatable :: mcp_output_units(:), mcp_temporary_units(:)
end module mcp_generation_options
