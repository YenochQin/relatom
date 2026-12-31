module orbital_samples
    use iso_fortran_env, only: real64
    use radial_grid_state, only: radial_point_count
    use radial_wavefunctions, only: orbitals=>current_radial_orbitals
    use debug_output_settings, only: angular_debug_unit,ensure_debug_output,rmcdhf_debug_flags
    use atomic_calculation_state, only: working_tolerance
    implicit none (type, external)
    private
    public :: sample_target, store_last_estimate, complete_table

    type :: sample_target
        integer :: orbital,extent,unresolved=0
    end type
contains
    subroutine store_last_estimate(target,point,large,small)
        type(sample_target), intent(inout) :: target
        integer, intent(in) :: point
        real(real64), intent(in) :: large,small
        target%unresolved=target%unresolved+1
        orbitals%large_components(point,target%orbital) = large
        orbitals%small_components(point,target%orbital) = small
    end subroutine

    subroutine complete_table(target)
        type(sample_target), intent(in) :: target
        orbitals%large_components(target%extent+1:radial_point_count,target%orbital) = 0.0_real64
        orbitals%small_components(target%extent+1:radial_point_count,target%orbital) = 0.0_real64
        if (rmcdhf_debug_flags(3) .and. target%unresolved>0) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,&
                &"interpolate_radial_orbital: Interpolation procedure not converged to",1es20.12e3," for ",1i3," of ",1i3,&
                &" tabulation points")') working_tolerance, target%unresolved, &
                & target%extent
        end if
    end subroutine
end module orbital_samples
