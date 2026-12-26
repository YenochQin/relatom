! Evaluate radial overlaps of equal-kappa pairs after loading the biorthogonal orbital sets.
module calculate_biorthogonal_overlap_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_biorthogonal_overlap
contains

    subroutine calculate_biorthogonal_overlap
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use biorthogonal_orbital_sets, only: final_orbital_count, initial_orbital_count, final_orbital_kappa, &
            initial_orbital_kappa
        use weighted_radial_overlap, only: calculate_biorthogonal_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: initial_orbital_index, final_orbital_index
        real(real64) :: radial_overlap

        do initial_orbital_index = 1, initial_orbital_count
            do final_orbital_index = 1, final_orbital_count
                if (initial_orbital_kappa(initial_orbital_index) /= final_orbital_kappa(final_orbital_index)) cycle
                call calculate_biorthogonal_radial_overlap(initial_orbital_index, final_orbital_index, radial_overlap)
            end do
        end do

        return
    end subroutine calculate_biorthogonal_overlap
end module calculate_biorthogonal_overlap_interface
