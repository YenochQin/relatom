! Predictable coefficients isolate the actual MCP reader and potential assembly.
module csf_density_matrix_element_interface
    implicit none (type, external)
    private
    public :: csf_density_matrix_element
contains
    function csf_density_matrix_element(extended_optimal_level, bra_csf_index, ket_csf_index, symmetry_block_index) result(value)
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: bra_csf_index, ket_csf_index
        integer :: symmetry_block_index
        real(real64) :: value
        value = 1.0_real64
    end function csf_density_matrix_element
end module csf_density_matrix_element_interface

module direct_angular_coefficient_interface
    implicit none (type, external)
    private
    public :: direct_angular_coefficient
contains
    function direct_angular_coefficient(multipole_rank, csf_index, orbital_a, orbital_b) result(value)
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)
        integer, intent(in) :: multipole_rank, orbital_a, orbital_b
        integer :: csf_index
        real(real64) :: value
        value = 0.0_real64
    end function direct_angular_coefficient
end module direct_angular_coefficient_interface

module exchange_angular_coefficient_interface
    implicit none (type, external)
    private
    public :: exchange_angular_coefficient
contains
    function exchange_angular_coefficient(multipole_rank, csf_index, orbital_a, orbital_b) result(value)
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)
        integer :: multipole_rank, csf_index
        integer, intent(in) :: orbital_a, orbital_b
        real(real64) :: value
        value = 0.0_real64
    end function exchange_angular_coefficient
end module exchange_angular_coefficient_interface

! Keep the matrix and multiplier probes independent of radial solvers.
module one_electron_radial_integral
    use iso_fortran_env, only: real64
    implicit none (type, external)
contains
    real(real64) function integrate_one_electron_radial(a,b,mode) result(value)
        integer, intent(in) :: a,b,mode
        if (a+b /= 3) error stop "unexpected radial pair"
        value = merge(2.0_real64,0.0_real64,mode == 0)
    end function
end module

module radial_quadrature
    use iso_fortran_env, only: real64
    use radial_quadrature_workspace, only: radial_workspace_a
    implicit none (type, external)
contains
    subroutine integrate_radial_grid(integral)
        real(real64), intent(out) :: integral
        integral = radial_workspace_a(2)
    end subroutine
end module
