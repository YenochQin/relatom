! Holds energy shifts, eigenvalues, and CSF mixing coefficients for the active, final, and initial states.
module eigenstate_expansions
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Add each Hamiltonian shift to the corresponding shifted eigenvalues to recover energies in Hartree.
    real(real64) :: hamiltonian_energy_shift, final_hamiltonian_energy_shift, initial_hamiltonian_energy_shift
    real(real64), allocatable :: shifted_eigenvalues(:)
    real(real64), pointer :: final_shifted_eigenvalues(:), initial_shifted_eigenvalues(:)
    ! The mixing arrays hold dimensionless CSF coefficients with each selected root's column stored contiguously.
    real(real64), allocatable :: csf_mixing_coefficients(:)
    real(real64), pointer :: final_csf_mixing_coefficients(:), initial_csf_mixing_coefficients(:)
end module eigenstate_expansions
