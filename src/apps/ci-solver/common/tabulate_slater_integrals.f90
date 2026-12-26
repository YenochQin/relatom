module tabulate_slater_integrals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: tabulate_slater_integrals
contains

    ! Enumerate the canonical Slater quartets in rank order. Assign one-based entry i to rank mod(i, mpi_process_count).
    subroutine tabulate_slater_integrals(mpi_rank, mpi_process_count, slater_integral_count, max_orbital_two_j)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use distributed_slater_integrals, only: local_slater_integral_indices, local_slater_integral_values
        use coulomb_rank_offsets, only: maximum_coulomb_multipole_rank, coulomb_integral_offsets_by_rank
        use orbital_csf_basis, only: orbital_count, orbital_l, orbital_two_j
        use slater_radial_integral, only: calculate_slater_radial_integral

        ! Procedure interfaces
        use satisfies_coulomb_triangle_interface, only: satisfies_coulomb_triangle
        implicit none (type, external)

        ! Arguments
        integer :: table_entry_index
        integer, intent(in) :: mpi_rank, mpi_process_count
        integer, intent(out) :: slater_integral_count, max_orbital_two_j

        ! Local declarations
        integer :: storage_status
        logical :: gen
        integer :: orbital_index_base, orbital_scan_index, multipole_rank, orbital_index, orbital_b, orbital_c, orbital_d

        orbital_index_base = orbital_count + 1
        coulomb_integral_offsets_by_rank(0) = 1
        ! Check the largest orbital 2j against the configured multipole capacity.
        max_orbital_two_j = orbital_two_j(1)
        do orbital_scan_index = 2, orbital_count
            if (orbital_two_j(orbital_scan_index) > max_orbital_two_j) max_orbital_two_j = orbital_two_j(orbital_scan_index)
        end do

        if (max_orbital_two_j > maximum_coulomb_multipole_rank) then
            stop "tabulate_slater_integrals: maximum multipole rank is too small"
        end if
        ! Count the canonical quartets before allocating the table.
        gen = .false.

        do
            slater_integral_count = 0
            do multipole_rank = 0, max_orbital_two_j
                do orbital_index = 1, orbital_count
                    do orbital_b = orbital_index, orbital_count
                        do orbital_c = orbital_index, orbital_count
                            if (satisfies_coulomb_triangle(orbital_l(orbital_index),multipole_rank,orbital_l(orbital_c))) then
                                do orbital_d = orbital_b, orbital_count
                                    if (satisfies_coulomb_triangle(orbital_l(orbital_b),multipole_rank,orbital_l(orbital_d))) then
                                        slater_integral_count = slater_integral_count + 1
                                        if (gen .and. (mod(slater_integral_count,mpi_process_count) == mpi_rank)) then
                                            local_slater_integral_indices(slater_integral_count) = &
                                                ((orbital_index*orbital_index_base+orbital_b)*orbital_index_base+orbital_c) &
                                                *orbital_index_base+orbital_d
                                            local_slater_integral_values(slater_integral_count) = calculate_slater_radial_integral &
                                                (orbital_index,orbital_b,orbital_c,orbital_d,multipole_rank)
                                        end if
                                    end if
                                end do
                            end if
                        end do
                    end do
                end do
                coulomb_integral_offsets_by_rank(multipole_rank+1) = slater_integral_count + 1
            end do
            ! Allocate memory for integral book keeping
            if (gen) exit
            allocate(local_slater_integral_indices(slater_integral_count), stat=storage_status)
            if (storage_status /= 0) error stop "tabulate_slater_integrals: cannot allocate local_slater_integral_indices"
            allocate(local_slater_integral_values(slater_integral_count), stat=storage_status)
            if (storage_status /= 0) error stop "tabulate_slater_integrals: cannot allocate local_slater_integral_values"

            ! Unassigned positions remain zero for the caller's elementwise MPI reduction.

            do table_entry_index = 1, slater_integral_count
                local_slater_integral_indices(table_entry_index) = 0
                local_slater_integral_values(table_entry_index) = 0.0_real64
            end do

            if (mpi_rank == 0)                                               &
                &      write (output_unit, "(a,i0,a)") "Allocating space for ", slater_integral_count, " Rk integrals"

            gen = .true.
        end do

        return
    end subroutine tabulate_slater_integrals
end module tabulate_slater_integrals_interface
