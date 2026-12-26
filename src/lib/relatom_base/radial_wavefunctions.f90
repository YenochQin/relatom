module radial_wavefunctions
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters, only: max_orbitals, max_radial_points
    implicit none (type, external)

    ! Module interface
    private :: real64, max_radial_points

    ! The readers allocate all four fields together. Samples are indexed
    ! by grid point, then by orbital. A zero last index marks an orbital still to load.
    type :: radial_orbital_set
        real(real64), allocatable :: large_components(:,:), small_components(:,:)
        real(real64), allocatable :: origin_parameters(:)
        integer, allocatable :: last_grid_index(:)
    end type radial_orbital_set

    ! Module state
    ! The origin coefficient is stored separately from the samples, which vanish at the origin.
    type(radial_orbital_set), allocatable :: current_radial_orbitals, initial_radial_orbitals, final_radial_orbitals

contains

    ! Replace the old set and leave no partial allocation on failure.
    subroutine allocate_radial_orbital_set(orbitals, orbital_count, status)
        type(radial_orbital_set), allocatable, intent(out) :: orbitals
        integer, intent(in) :: orbital_count
        integer, intent(out) :: status

        status = 1
        if (orbital_count < 0 .or. orbital_count > max_orbitals) return
        allocate(orbitals, stat=status)
        if (status /= 0) return
        allocate(orbitals%large_components(max_radial_points,orbital_count), &
            orbitals%small_components(max_radial_points,orbital_count), orbitals%origin_parameters(orbital_count), &
            orbitals%last_grid_index(orbital_count), stat=status)
        if (status /= 0) then
            deallocate(orbitals)
            return
        end if
        orbitals%large_components = 0.0_real64
        orbitals%small_components = 0.0_real64
        orbitals%origin_parameters = 0.0_real64
        orbitals%last_grid_index = 0
    end subroutine allocate_radial_orbital_set
end module radial_wavefunctions
