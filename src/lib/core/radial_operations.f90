module radial_operations
    use physical_constants, only: initialize_physical_constants
    use radial_grid_setup, only: initialize_radial_grid
    use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
    use one_electron_radial_integral, only: integrate_one_electron_radial
    use slater_radial_integral, only: calculate_slater_radial_integral
    implicit none (type, external)
    private
    public :: initialize_physical_constants, initialize_radial_grid
    public :: calculate_nuclear_coulomb_potential, integrate_one_electron_radial, calculate_slater_radial_integral
end module radial_operations
