module apply_lagrange_constraints_interface
    use iso_fortran_env, only: real64
    use multiplier_source, only: multiplier_scales,multiplier_partner,add_partner
    use orbital_lagrange_multipliers, only: lagrange_multiplier_values,lagrange_multiplier_count
    use scf_phase_analysis, only: phase_sign
    implicit none (type, external)
    private
    public :: apply_lagrange_constraints
contains
    ! Scale the multiplier source by the orbital occupation and the speed of light.
    ! Divide the shared term by the process count before MPI sums the rank-local exchange sources.
    subroutine apply_lagrange_constraints(orbital_index, mpi_process_count, frozen_flips)
        integer, intent(in) :: orbital_index
        integer, intent(in) :: mpi_process_count
        integer, optional, intent(in) :: frozen_flips(2)
        integer :: i,partner
        real(real64) :: cutoff,normalization,rank_scale,scaled
        if (lagrange_multiplier_count==0) return
        call multiplier_scales(orbital_index,mpi_process_count,cutoff,normalization,rank_scale)
        do i=1,lagrange_multiplier_count
            partner=multiplier_partner(orbital_index,i,cutoff,normalization)
            if (partner==0) cycle
            scaled=lagrange_multiplier_values(i)*rank_scale
            if (present(frozen_flips)) scaled=scaled*phase_sign(partner,frozen_flips)
            call add_partner(partner,scaled)
        end do
    end subroutine
end module apply_lagrange_constraints_interface
