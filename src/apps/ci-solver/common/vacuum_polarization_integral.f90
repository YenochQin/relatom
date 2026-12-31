! Evaluate a vacuum-polarization contribution to the Hamiltonian.
module vacuum_polarization_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: vacuum_polarization_integral
contains

    ! Integrate the two-component radial overlap weighted by the vacuum-polarization potential and grid Jacobian in zdist.
    real(real64)  function vacuum_polarization_integral (first_orbital,second_orbital)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: integration_last_index, radial_workspace_a
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: first_orbital, second_orbital

        ! Local constants

        ! Local declarations
        integer :: radial_index

        integration_last_index = min (orbitals%last_grid_index(first_orbital),orbitals%last_grid_index(second_orbital))
        radial_workspace_a(1)  = 0
        do radial_index = 2,integration_last_index
            radial_workspace_a(radial_index) = (orbitals%large_components(radial_index,first_orbital)*orbitals%large_components &
                (radial_index,second_orbital)+ &
                orbitals%small_components(radial_index, &
                & first_orbital)* &
                & orbitals%small_components(radial_index,second_orbital))                  &
                *zdist(radial_index)
        end do
        call integrate_radial_grid (vacuum_polarization_integral)
        return

    end function vacuum_polarization_integral
end module vacuum_polarization_integral_interface
