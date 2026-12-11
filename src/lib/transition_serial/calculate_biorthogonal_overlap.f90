! Print radial overlaps for initial and final orbitals with matching kappa.
module calculate_biorthogonal_overlap_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_biorthogonal_overlap
contains

    subroutine calculate_biorthogonal_overlap
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use biorthogonal_orbital_sets, only: final_orbital_symmetry_labels, initial_orbital_symmetry_labels, &
            final_orbital_count, initial_orbital_count, final_orbital_principal_n, final_orbital_kappa, &
            initial_orbital_principal_n, initial_orbital_kappa
        use weighted_radial_overlap, only: calculate_biorthogonal_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: initial_orbital_index, final_orbital_index
        real(real64) :: radial_overlap

        do initial_orbital_index = 1, initial_orbital_count
            do final_orbital_index = 1, final_orbital_count
                if (initial_orbital_kappa(initial_orbital_index) /= final_orbital_kappa(final_orbital_index)) cycle
                ! The shared quadrature stops at the shorter of the two radial supports.
                call calculate_biorthogonal_radial_overlap(initial_orbital_index, final_orbital_index, radial_overlap)

                write (output_unit,'(a,i2,a,a,i2,a,a,es20.12e3)') "<",initial_orbital_principal_n(initial_orbital_index), &
                    initial_orbital_symmetry_labels(initial_orbital_index), &
                    "|",final_orbital_principal_n(final_orbital_index),final_orbital_symmetry_labels(final_orbital_index),"> =", &
                    radial_overlap
            end do
        end do

        return
    end subroutine calculate_biorthogonal_overlap
end module calculate_biorthogonal_overlap_interface
