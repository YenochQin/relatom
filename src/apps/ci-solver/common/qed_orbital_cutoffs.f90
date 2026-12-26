module qed_orbital_cutoffs
    implicit none (type, external)

    ! Module state
    ! -1 disables diagonal self-energy corrections in the RCI Hamiltonian.
    integer :: self_energy_max_principal_n = -1
end module qed_orbital_cutoffs
