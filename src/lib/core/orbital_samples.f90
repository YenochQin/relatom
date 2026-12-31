module orbital_samples
    use iso_fortran_env, only: real64
    use radial_grid_state, only: radial_point_count
    use radial_wavefunctions, only: orbitals=>current_radial_orbitals
    implicit none (type, external)
    private
    public :: sample_target, store_last_estimate, complete_table

    type :: sample_target
        integer :: orbital,extent
    end type
contains
    subroutine store_last_estimate(target,point,large,small)
        type(sample_target), intent(in) :: target
        integer, intent(in) :: point
        real(real64), intent(in) :: large,small
        orbitals%large_components(point,target%orbital) = large
        orbitals%small_components(point,target%orbital) = small
    end subroutine

    subroutine complete_table(target)
        type(sample_target), intent(in) :: target
        orbitals%large_components(target%extent+1:radial_point_count,target%orbital) = 0.0_real64
        orbitals%small_components(target%extent+1:radial_point_count,target%orbital) = 0.0_real64
    end subroutine
end module orbital_samples
