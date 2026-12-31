module angular_pair_operations
    use angular_pair_kernels, only: scalar_pair, coulomb_pair, reserve_position, emit_term
    implicit none (type, external)
    private
    public :: scalar_pair, coulomb_pair, reserve_position, emit_term
end module angular_pair_operations
