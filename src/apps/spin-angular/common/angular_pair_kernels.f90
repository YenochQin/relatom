! Static imports. There is no run-time dispatch in the pair loop.
module angular_pair_kernels
    use angular_emission, only: emit_term
    use angular_scratch, only: reserve_position
    use one_electron_scalar_coefficients, only: scalar_pair => calculate_one_electron_scalar_coefficients
    use two_electron_angular_coefficients, only: coulomb_pair => calculate_coulomb_pair
    implicit none (type, external)
    private
    public :: emit_term, reserve_position, scalar_pair, coulomb_pair
end module angular_pair_kernels
