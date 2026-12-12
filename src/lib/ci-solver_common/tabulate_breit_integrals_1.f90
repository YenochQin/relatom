! Precompute the first group of Breit radial integrals used by the CI matrix.
module tabulate_breit_integrals_1_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: tabulate_breit_integrals_1
contains

    ! Count the first-group entries by rank, then have each process fill its assigned table positions.
    subroutine tabulate_breit_integrals_1 (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
        !  Module dependencies
        use breit_integral_tables, only: breit_integral_indices_1, breit_integral_values_1
        use orbital_csf_basis, only: orbital_two_j, orbital_count
        use breit_rank_offsets, only: maximum_breit_multipole_rank, first_breit_integral_group_offsets

        ! Procedure interfaces
        use lookup_breit_radial_integral_interface, only: lookup_breit_radial_integral
        use satisfies_breit_group1_triangle_interface, only: satisfies_breit_group1_triangle

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        implicit none (type, external)

        ! Arguments
        integer :: table_entry_index
        integer, intent(in) :: mpi_rank, mpi_process_count
        integer             :: integral_count, max_orbital_two_j

        ! Local declarations
        integer :: storage_status
        logical :: compute_values
        integer :: orbital_scan_index, orbital_label_radix, multipole_rank, orbital_index, orbital_b, orbital_c, orbital_d

        orbital_label_radix = orbital_count + 1
        first_breit_integral_group_offsets(0) = 1
        ! Check the largest orbital 2j against the configured multipole capacity.
        max_orbital_two_j = orbital_two_j(1)
        do orbital_scan_index = 2, orbital_count
            if (orbital_two_j(orbital_scan_index) > max_orbital_two_j) max_orbital_two_j = orbital_two_j(orbital_scan_index)
        end do

        if (max_orbital_two_j > maximum_breit_multipole_rank) then
            stop "tabulate_breit_integrals_1: maximum multipole rank is too small"
        end if
        ! Count the ordered four-orbital combinations before allocating the table.
        compute_values = .false.

        do
            integral_count = 0
            ! The group-1 triangle tests l=k-1,k,k+1. Its last allowed k is max(2j)+1.
            do multipole_rank = 0, max_orbital_two_j+1
                do orbital_index = 1, orbital_count
                    do orbital_b = 1, orbital_count
                        do orbital_c = 1, orbital_count
                            do orbital_d = 1, orbital_count
                                if (satisfies_breit_group1_triangle(orbital_index,orbital_b,orbital_c,orbital_d, &
                                    multipole_rank)) then
                                    integral_count = integral_count + 1
                                    if (compute_values .and.(mod(integral_count,mpi_process_count) == mpi_rank)) then
                                        breit_integral_indices_1(integral_count) = &
                                            ((orbital_index*orbital_label_radix+orbital_b)*orbital_label_radix+orbital_c)* &
                                            orbital_label_radix+orbital_d
                                        breit_integral_values_1(integral_count) = lookup_breit_radial_integral (1, &
                                            orbital_index,orbital_b,orbital_c,orbital_d,multipole_rank)
                                    end if
                                end if
                            end do
                        end do
                    end do
                end do
                first_breit_integral_group_offsets(multipole_rank+1) = integral_count + 1
            end do
            ! Allocate memory for integral book keeping
            if (compute_values) exit
            allocate(breit_integral_indices_1(integral_count), stat=storage_status)
            if (storage_status /= 0) error stop "tabulate_breit_integrals_1: cannot allocate breit_integral_indices_1"
            allocate(breit_integral_values_1(integral_count), stat=storage_status)
            if (storage_status /= 0) error stop "tabulate_breit_integrals_1: cannot allocate breit_integral_values_1"

            ! Unassigned positions remain zero for the caller's elementwise MPI reduction.

            do table_entry_index = 1, integral_count
                breit_integral_indices_1(table_entry_index) = 0
                breit_integral_values_1(table_entry_index) = 0.0_real64
            end do

            if (mpi_rank == 0)                                         &
                write (output_unit, "(a,i0,a)") "Computing ", integral_count, " Breit integrals of type 1"

            compute_values = .true.
        end do

        return
    end subroutine tabulate_breit_integrals_1
end module tabulate_breit_integrals_1_interface
