module tabulate_self_energy_integrals_interface
    implicit none (type, external)

    private
    public :: tabulate_self_energy_integrals
contains

    subroutine tabulate_self_energy_integrals(orbital_self_energy_integrals)
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals
        use qed_orbital_cutoffs, only: self_energy_max_principal_n
        use self_energy_integral_tabulation, only: tabulate_self_energy_integrals_for_cutoff
        implicit none (type, external)

        real(real64), intent(out) :: orbital_self_energy_integrals(max_orbitals)

        call tabulate_self_energy_integrals_for_cutoff(orbital_self_energy_integrals, self_energy_max_principal_n)
    end subroutine tabulate_self_energy_integrals
end module tabulate_self_energy_integrals_interface
