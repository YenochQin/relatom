! Form the radial overlap matrix used to check orbital orthogonality.
module calculate_orbital_overlap_matrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_orbital_overlap_matrix
contains

    subroutine calculate_orbital_overlap_matrix
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use radial_quadrature_workspace, only: radial_workspace_a
        use biorthogonal_orbital_sets, only: final_orbital_symmetry_labels, initial_orbital_symmetry_labels, &
            final_orbital_count, initial_orbital_count, final_orbital_principal_n, final_orbital_kappa, &
            initial_orbital_principal_n, initial_orbital_kappa
        use mpi_state, only: mpi_rank
        use weighted_radial_overlap, only: calculate_biorthogonal_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: initial_orbital_index, final_orbital_index
        real(real64) :: radial_overlap

        do initial_orbital_index = 1, initial_orbital_count
            do final_orbital_index = 1, final_orbital_count
                if (initial_orbital_kappa(initial_orbital_index) /= final_orbital_kappa(final_orbital_index)) cycle
                ! Clear the full workspace for the orbital orthogonality check.
                radial_workspace_a = 0.0_real64
                call calculate_biorthogonal_radial_overlap(initial_orbital_index, final_orbital_index, radial_overlap)
                if (mpi_rank == 0)                                          &
                    write (output_unit,'(a,i2,a,a,i2,a,a,es20.12e3)') "<",initial_orbital_principal_n(initial_orbital_index), &
                        initial_orbital_symmetry_labels(initial_orbital_index),"|", &
                            & final_orbital_principal_n(final_orbital_index), &
                            & final_orbital_symmetry_labels(final_orbital_index),"> =",&
                    radial_overlap
            end do
        end do

        return
    end subroutine calculate_orbital_overlap_matrix
end module calculate_orbital_overlap_matrix_interface
