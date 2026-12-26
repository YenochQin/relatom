! Combine the radial vacuum-polarization contributions used in RCI.
module build_vacuum_polarization_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_vacuum_polarization
contains

    ! Form the second- and fourth-order Fullerton-Rinker potential in radial_workspace_b.
    subroutine build_vacuum_polarization
        ! Module dependencies
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use nuclear_charge_distribution, only: zdist
        use radial_quadrature_workspace, only: integration_last_index

        ! Procedure interfaces
        use build_second_order_vacuum_polarization_interface, only: build_second_order_vacuum_polarization
        use build_fourth_order_vacuum_polarization_interface, only: build_fourth_order_vacuum_polarization
        implicit none (type, external)

        ! Weight the nuclear density by r * dr/dt for the finite-nucleus quadratures.
        zdist(:integration_last_index) = &
            zdist(:integration_last_index)*radial_grid(:integration_last_index)*radial_grid_derivative(:integration_last_index)
        call build_second_order_vacuum_polarization
        ! Add the fourth-order contribution to the second-order potential in workspace B.
        call build_fourth_order_vacuum_polarization
        return
    end subroutine build_vacuum_polarization
end module build_vacuum_polarization_interface
