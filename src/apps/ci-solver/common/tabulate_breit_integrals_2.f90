! Precompute the second group of Breit radial integrals used by the CI matrix.
module tabulate_breit_integrals_2_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: tabulate_breit_integrals_2
contains

    ! Size the table from pair counts and then enumerate quartets once in label order.
    subroutine tabulate_breit_integrals_2 (mpi_rank, mpi_process_count, integral_count, max_orbital_two_j)
        !  Module dependencies
        use breit_integral_tables, only: breit_integral_indices_2, breit_integral_values_2
        use orbital_csf_basis, only: orbital_two_j, orbital_count, orbital_l
        use breit_table_layout, only: breit_table_size
        use breit_bessel_cache_keys, only: breit_bessel_kernel_keys
        use breit_rank_offsets, only: maximum_breit_multipole_rank, second_breit_integral_group_offsets

        ! Procedure interfaces
        use lookup_breit_radial_integral_interface, only: lookup_breit_radial_integral
        use satisfies_breit_group2_triangle_interface, only: satisfies_breit_group2_triangle

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64, output_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mpi_rank, mpi_process_count
        integer             :: integral_count, max_orbital_two_j

        ! Local declarations
        integer :: storage_status
        integer(int64) :: entries
        integer :: orbital_scan_index, orbital_label_radix, multipole_rank, orbital_index, orbital_b, orbital_c, orbital_d

        orbital_label_radix = orbital_count + 1
        ! Check the largest orbital 2j against the configured multipole capacity.
        max_orbital_two_j = orbital_two_j(1)
        do orbital_scan_index = 2, orbital_count
            if (orbital_two_j(orbital_scan_index) > max_orbital_two_j) max_orbital_two_j = orbital_two_j(orbital_scan_index)
        end do

        if (max_orbital_two_j > maximum_breit_multipole_rank) then
            error stop "tabulate_breit_integrals_2: maximum multipole rank is too small"
        end if
        entries = breit_table_size(2,orbital_l(:orbital_count),orbital_two_j(:orbital_count))
        if (entries >= huge(0)) error stop "Breit group 2 offset overflow"
        if (allocated(breit_integral_indices_2)) deallocate(breit_integral_indices_2,breit_integral_values_2)
        allocate(breit_integral_indices_2(entries),breit_integral_values_2(entries),stat=storage_status)
        if (storage_status /= 0) error stop "Cannot allocate Breit group 2"
        ! Unassigned positions must stay zero for the MPI sum.
        breit_integral_indices_2 = 0
        breit_integral_values_2 = 0.0_real64
        breit_bessel_kernel_keys = 0
        second_breit_integral_group_offsets = int(entries)+1
        second_breit_integral_group_offsets(0:1) = 1
        if (mpi_rank == 0) write(output_unit,'(a,i0,a)') "Computing ",entries," Breit integrals of type 2"
        integral_count = 0
        do multipole_rank = 1, max_orbital_two_j
            do orbital_index = 1, orbital_count
                do orbital_b = 1, orbital_count
                    do orbital_c = 1, orbital_count
                        do orbital_d = 1, orbital_count
                            if (satisfies_breit_group2_triangle(orbital_index,orbital_b,orbital_c,orbital_d, &
                                multipole_rank)) then
                                if (integral_count >= entries) error stop "Breit table underestimated"
                                integral_count = integral_count + 1
                                if (mod(integral_count,mpi_process_count) == mpi_rank) then
                                    breit_integral_indices_2(integral_count) = &
                                        ((orbital_index*orbital_label_radix+orbital_b)*orbital_label_radix+orbital_c)* &
                                        orbital_label_radix+orbital_d
                                    breit_integral_values_2(integral_count) = lookup_breit_radial_integral (2, &
                                        orbital_index,orbital_b,orbital_c,orbital_d,multipole_rank)
                                end if
                            end if
                        end do
                    end do
                end do
            end do
            second_breit_integral_group_offsets(multipole_rank+1) = integral_count + 1
        end do
        if (integral_count /= entries) error stop "Breit table count mismatch"
    end subroutine tabulate_breit_integrals_2
end module tabulate_breit_integrals_2_interface
