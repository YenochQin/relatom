! Build one symmetry block of the CI Hamiltonian from angular and radial integrals.
module assemble_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_hamiltonian_block
contains

    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count, column_ends)
        use mpi_indexed_mcp, only: decode_mcp_label
        use rmcdhf_mcp_io, only: mcp_cursor, mcp_buffer, start_channel, next_group, read_segment, &
            profile_channel, read_batch_records, mcp_now
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets
        use mcp_file_metadata, only: max_mcp_file_multipole_rank
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa, orbital_two_j
        use symmetry_block_offsets, only: csf_offsets_by_block
        use csf_quantum_queries, only: csf_occupation
        use one_electron_radial_integral, only: integrate_one_electron_radial

        ! Procedure interfaces
        use direct_angular_coefficient_interface, only: direct_angular_coefficient

        ! Module dependencies
        use slater_radial_integral, only: calculate_slater_radial_integral

        ! Procedure interfaces
        use exchange_angular_coefficient_interface, only: exchange_angular_coefficient
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index
        integer , intent(in) :: mpi_rank
        integer , intent(in) :: mpi_process_count
        integer, intent(in) :: column_ends(0:)

        integer(int64) :: diagonal_element_index
        integer :: block_csf_offset, orbital_index, csf_index, csf_orbital_occupation, highest_relevant_multipole_rank, &
            & multipole_rank, same_orbital_rank_limit, partner_orbital_index, &
            first_orbital_two_j, second_orbital_two_j, minimum_exchange_rank, maximum_exchange_rank, &
                & contribution_index, sparse_matrix_entry_index, mcp_channel, segment_contribution_count, &
                & decoded_integral_orbital_indices(4)
        integer(int64) :: first_contribution_index
        real(real64) :: diagonal_one_electron_integral, angular_coefficient, same_orbital_monopole_integral, &
            & same_orbital_direct_integral, distinct_orbital_monopole_integral, exchange_radial_integral, radial_integral_value
        logical :: radial_integral_evaluated
        real(real64) :: timing_start
        type(mcp_cursor) :: cursor
        type(mcp_buffer) :: buffer

        block_csf_offset = csf_offsets_by_block(symmetry_block_index)
        ! Accumulate diagonal terms that do not require MCP coefficients

        ! Piece involving I(a,a) integrals

        do orbital_index = 1, orbital_count
            radial_integral_evaluated = .false.
            do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                csf_orbital_occupation = csf_occupation(orbital_index,csf_index + block_csf_offset)
                if (csf_orbital_occupation <= 0) cycle
                ! Occupation number not zero ...
                if (.not.radial_integral_evaluated) then
                    diagonal_one_electron_integral = integrate_one_electron_radial(orbital_index,orbital_index,0)
                    radial_integral_evaluated = .true.
                end if
                diagonal_element_index = stored_segment_end_offsets(csf_index)
                hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) + &
                    & csf_orbital_occupation*diagonal_one_electron_integral
            end do
        end do

        ! Accumulate the monopole direct Slater integrals F^0(a,a).

        do orbital_index = 1, orbital_count
            radial_integral_evaluated = .false.
            do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                angular_coefficient = direct_angular_coefficient(0,csf_index + block_csf_offset,orbital_index,orbital_index)
                if (angular_coefficient == 0.0_real64) cycle
                ! Angular coefficient not zero ...
                if (.not.radial_integral_evaluated) then
                    same_orbital_monopole_integral = calculate_slater_radial_integral(orbital_index,orbital_index, &
                        & orbital_index,orbital_index,0)
                    radial_integral_evaluated = .true.
                end if
                diagonal_element_index = stored_segment_end_offsets(csf_index)
                hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) + &
                    & angular_coefficient*same_orbital_monopole_integral
            end do
        end do

        ! Accumulate the higher even ranks of the direct Slater integrals F^k(a,a).

        highest_relevant_multipole_rank = 0
        multipole_rank = 0
        do
            multipole_rank = multipole_rank + 2
            do orbital_index = 1, orbital_count
                same_orbital_rank_limit = orbital_two_j(orbital_index) - 1
                highest_relevant_multipole_rank = max0(same_orbital_rank_limit,highest_relevant_multipole_rank)
                if (multipole_rank > same_orbital_rank_limit) cycle
                radial_integral_evaluated = .false.

                do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                    angular_coefficient = direct_angular_coefficient(multipole_rank,csf_index + block_csf_offset, &
                        & orbital_index,orbital_index)
                    if (angular_coefficient == 0.0_real64) cycle
                    if (.not.radial_integral_evaluated) then
                        same_orbital_direct_integral = calculate_slater_radial_integral(orbital_index,orbital_index, &
                            & orbital_index,orbital_index,multipole_rank)
                        radial_integral_evaluated = .true.
                    end if
                    diagonal_element_index = stored_segment_end_offsets(csf_index)
                    hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) + &
                        & angular_coefficient*same_orbital_direct_integral
                end do
            end do
            if (multipole_rank >= highest_relevant_multipole_rank) exit
        end do

        ! Accumulate direct Slater integrals F^0(a,b) between distinct orbitals.

        do orbital_index = 1, orbital_count - 1
            do partner_orbital_index = orbital_index + 1, orbital_count
                radial_integral_evaluated = .false.
                do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                    angular_coefficient = direct_angular_coefficient(0,csf_index + block_csf_offset,orbital_index, &
                        & partner_orbital_index)
                    if (angular_coefficient == 0.0_real64) cycle
                    if (.not.radial_integral_evaluated) then
                        distinct_orbital_monopole_integral = calculate_slater_radial_integral(orbital_index, &
                            & partner_orbital_index,orbital_index,partner_orbital_index,0)
                        radial_integral_evaluated = .true.
                    end if
                    diagonal_element_index = stored_segment_end_offsets(csf_index)
                    hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) + &
                        & angular_coefficient*distinct_orbital_monopole_integral
                end do
            end do
        end do

        ! Accumulate exchange Slater integrals G^k(a,b) between distinct orbitals.

        highest_relevant_multipole_rank = 0
        multipole_rank = -1
        do
            multipole_rank = multipole_rank + 1
            do orbital_index = 1, orbital_count - 1
                first_orbital_two_j = orbital_two_j(orbital_index)
                do partner_orbital_index = orbital_index + 1, orbital_count
                    second_orbital_two_j = orbital_two_j(partner_orbital_index)
                    radial_integral_evaluated = .false.
                    if (orbital_kappa(orbital_index)*orbital_kappa(partner_orbital_index) > 0) then
                        minimum_exchange_rank = abs((first_orbital_two_j - second_orbital_two_j)/2)
                    else
                        minimum_exchange_rank = abs((first_orbital_two_j - second_orbital_two_j)/2) + 1
                    end if
                    if (mod(multipole_rank - minimum_exchange_rank,2) /= 0) cycle

                    maximum_exchange_rank = (first_orbital_two_j + second_orbital_two_j)/2
                    highest_relevant_multipole_rank = max0(maximum_exchange_rank,highest_relevant_multipole_rank)
                    if (multipole_rank<minimum_exchange_rank .or. multipole_rank>maximum_exchange_rank) cycle

                    do csf_index = mpi_rank + 1, csf_count, mpi_process_count
                        angular_coefficient = exchange_angular_coefficient(multipole_rank,csf_index + block_csf_offset, &
                            & orbital_index,partner_orbital_index)
                        if (angular_coefficient == 0.0_real64) cycle
                        if (.not.radial_integral_evaluated) then
                            exchange_radial_integral = calculate_slater_radial_integral(orbital_index, &
                                & partner_orbital_index,partner_orbital_index,orbital_index,multipole_rank)
                            radial_integral_evaluated = .true.
                        end if
                        diagonal_element_index = stored_segment_end_offsets(csf_index)
                        hamiltonian_values(diagonal_element_index) = hamiltonian_values(diagonal_element_index) + &
                            & angular_coefficient*exchange_radial_integral
                    end do
                end do
            end do
            if (multipole_rank >= highest_relevant_multipole_rank) exit
        end do

        ! Read the groups in their original order and use the current radial integrals.
        do mcp_channel = 31, 32 + max_mcp_file_multipole_rank
            call start_channel(cursor,symmetry_block_index,mcp_channel)
            do while (next_group(cursor))
                timing_start = mcp_now()
                call decode_mcp_label(int(cursor%group%label),mcp_channel==31,decoded_integral_orbital_indices)
                cursor%decode_seconds = cursor%decode_seconds + (mcp_now() - timing_start)
                timing_start = mcp_now()
                if (mcp_channel == 31) then
                    radial_integral_value = integrate_one_electron_radial(decoded_integral_orbital_indices(1), &
                        & decoded_integral_orbital_indices(2),0)
                else
                    radial_integral_value = calculate_slater_radial_integral(decoded_integral_orbital_indices(1), &
                        & decoded_integral_orbital_indices(2),decoded_integral_orbital_indices(3), &
                        decoded_integral_orbital_indices(4),mcp_channel-32)
                end if
                cursor%radial_seconds = cursor%radial_seconds + (mcp_now() - timing_start)
                do first_contribution_index = 1, cursor%group%count, read_batch_records
                    segment_contribution_count = int(min(int(read_batch_records,int64),cursor%group%count- &
                        & first_contribution_index+1))
                    call read_segment(cursor,buffer,first_contribution_index,segment_contribution_count,column_ends)
                    timing_start = mcp_now()
                    do contribution_index = 1, segment_contribution_count
                        sparse_matrix_entry_index = buffer%positions(contribution_index)
                        hamiltonian_values(sparse_matrix_entry_index) = hamiltonian_values(sparse_matrix_entry_index) + &
                            & radial_integral_value*buffer%values(contribution_index)
                    end do
                    cursor%accumulate_seconds = cursor%accumulate_seconds + (mcp_now() - timing_start)
                end do
            end do
            call profile_channel("matrix",0,cursor)
        end do
    end subroutine assemble_hamiltonian_block
end module assemble_hamiltonian_block_interface
