! Build one symmetry block of the CI Hamiltonian from angular and radial integrals.
module assemble_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_hamiltonian_block
contains

    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count)
        ! Module dependencies
        use mcp_file_metadata, only: mcp_input_units
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use grasp_parameters,    only: orbital_index_radix
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets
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
        integer, intent(in) :: mpi_rank, mpi_process_count

        ! Local constants
        character(len=*), parameter :: routine_name = "assemble_hamiltonian_block"

        ! Local declarations
        integer :: storage_status
        integer(int64) :: diagonal_element_index
        integer :: block_csf_offset, orbital_index, csf_index, csf_orbital_occupation, highest_relevant_multipole_rank, &
            & multipole_rank, same_orbital_rank_limit, partner_orbital_index, &
            & first_orbital_two_j, second_orbital_two_j, minimum_exchange_rank&
            , maximum_exchange_rank, contribution_buffer_capacity, file_block_index, file_csf_count, &
                & file_coefficient_count, io_status, packed_orbital_label, &
                & contribution_count, &
                & file_csf_column, contribution_index, &
            sparse_matrix_entry_index, mcp_channel, orbital_d, orbital_c
        integer(int64) :: wide_sparse_matrix_entry_index
        real(real64) :: diagonal_one_electron_integral, angular_coefficient, same_orbital_monopole_integral, &
            & same_orbital_direct_integral, distinct_orbital_monopole_integral, exchange_radial_integral, radial_integral_value
        logical :: radial_integral_evaluated
        character :: mcp_record_signature*3
        real(real64), pointer :: buffered_angular_coefficients(:)
        integer, pointer :: buffered_matrix_positions(:)
        !
        !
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

        ! Local storage for reading mcpXXX files

        contribution_buffer_capacity = 1
        allocate(buffered_angular_coefficients(contribution_buffer_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "assemble_hamiltonian_block: cannot allocate buffered_angular_coefficients"
        allocate(buffered_matrix_positions(contribution_buffer_capacity), stat=storage_status)
        if (storage_status /= 0) error stop "assemble_hamiltonian_block: cannot allocate buffered_matrix_positions"

        ! Accumulate one-electron terms that require MCP coefficients

        read (mcp_input_units(31)) mcp_record_signature, file_block_index, file_csf_count, file_coefficient_count

        if (file_block_index /= symmetry_block_index) then
            write (error_unit, *) routine_name, ": file_block_index=", file_block_index, &
                " symmetry_block_index=", symmetry_block_index
            error stop
        end if
        if (file_csf_count /= csf_count) then
            write (error_unit, *) routine_name, ": file_csf_count=", file_csf_count, " csf_count=", csf_count
            error stop
        end if

        ! Loop over non-zero labels which have non-zero elements

        read (mcp_input_units(31), iostat=io_status) packed_orbital_label, contribution_count
        if (io_status /= 0) error stop "Cannot read packed_orbital_label and contribution_count for a one-electron integral"
        do while(packed_orbital_label/=0 .or. contribution_count/=0)

            ! decode the label of I(ab)
            orbital_index = mod(packed_orbital_label,orbital_index_radix)
            partner_orbital_index = packed_orbital_label/orbital_index_radix

            ! Compute radial integral I(ab)
            radial_integral_value = integrate_one_electron_radial(orbital_index,partner_orbital_index,0)

            ! Read column index, sparse matrix index, and coefficient
            ! for all contributions from this integral.
            if (contribution_count > contribution_buffer_capacity) then
                if (associated(buffered_angular_coefficients)) then
                    deallocate(buffered_angular_coefficients)
                else
                    write(error_unit,'(a)') "assemble_hamiltonian_block: buffered_angular_coefficients is not allocated"
                end if
                if (associated(buffered_matrix_positions)) then
                    deallocate(buffered_matrix_positions)
                else
                    write(error_unit,'(a)') "assemble_hamiltonian_block: buffered_matrix_positions is not allocated"
                end if
                contribution_buffer_capacity = contribution_count
                allocate(buffered_angular_coefficients(contribution_buffer_capacity), stat=storage_status)
                if (storage_status /= 0) error stop "assemble_hamiltonian_block: cannot allocate buffered_angular_coefficients"
                allocate(buffered_matrix_positions(contribution_buffer_capacity), stat=storage_status)
                if (storage_status /= 0) error stop "assemble_hamiltonian_block: cannot allocate buffered_matrix_positions"
            end if
            read (mcp_input_units(31)) (file_csf_column,buffered_matrix_positions(contribution_index), &
                & buffered_angular_coefficients(contribution_index),contribution_index=1,contribution_count)

            ! Store all the contributions from this integral
            do contribution_index = 1, contribution_count
                sparse_matrix_entry_index = buffered_matrix_positions(contribution_index)
                wide_sparse_matrix_entry_index = sparse_matrix_entry_index
                if (wide_sparse_matrix_entry_index > stored_matrix_element_count) then
                    write (error_unit, *) "  Invalid matrix position for the one-electron contribution"
                    write (error_unit, *) "  sparse_matrix_entry_index = ", sparse_matrix_entry_index, &
                        "  stored_matrix_element_count = ", stored_matrix_element_count
                    error stop
                end if
                hamiltonian_values(sparse_matrix_entry_index) = hamiltonian_values(sparse_matrix_entry_index) + &
                    & radial_integral_value*buffered_angular_coefficients(contribution_index)
            end do

            read (mcp_input_units(31), iostat=io_status) packed_orbital_label, contribution_count
            if (io_status == 0) cycle
            error stop "Cannot read packed_orbital_label and contribution_count for a one-electron integral"
        end do

        ! Accumulate two-electron terms that require MCP coefficients

        do mcp_channel = 32, 32 + max_mcp_file_multipole_rank
            multipole_rank = mcp_channel - 32

            read (mcp_input_units(mcp_channel)) mcp_record_signature, file_block_index, file_csf_count, file_coefficient_count

            if (file_block_index /= symmetry_block_index) then
                write (error_unit, *) routine_name, ": file_block_index=", file_block_index, &
                    " symmetry_block_index=", symmetry_block_index
                error stop
            end if
            if (file_csf_count /= csf_count) then
                write (error_unit, *) routine_name, ": file_csf_count=", file_csf_count, " csf_count=", csf_count
                error stop
            end if

            ! Loop over non-zero labels which have non-zero elements

            read (mcp_input_units(mcp_channel), iostat=io_status) packed_orbital_label, contribution_count
            if (io_status /= 0) error stop "Cannot read packed_orbital_label and contribution_count for a two-electron integral"
            do while(packed_orbital_label/=0 .or. contribution_count/=0)

                ! Unpack the orbital indices of R^k(abcd).
                orbital_d = mod(packed_orbital_label,orbital_index_radix)
                packed_orbital_label = packed_orbital_label/orbital_index_radix
                partner_orbital_index = mod(packed_orbital_label,orbital_index_radix)
                packed_orbital_label = packed_orbital_label/orbital_index_radix
                orbital_c = mod(packed_orbital_label,orbital_index_radix)
                orbital_index = packed_orbital_label/orbital_index_radix

                ! Compute radial integral
                radial_integral_value = calculate_slater_radial_integral(orbital_index,partner_orbital_index,orbital_c, &
                    & orbital_d,multipole_rank)

                ! Read column index, sparse matrix index, and coefficient
                ! for all contributions from this integral.
                if (contribution_count > contribution_buffer_capacity) then
                    if (associated(buffered_angular_coefficients)) then
                        deallocate(buffered_angular_coefficients)
                    else
                        write(error_unit,'(a)') "assemble_hamiltonian_block: buffered_angular_coefficients is not allocated"
                    end if
                    if (associated(buffered_matrix_positions)) then
                        deallocate(buffered_matrix_positions)
                    else
                        write(error_unit,'(a)') "assemble_hamiltonian_block: buffered_matrix_positions is not allocated"
                    end if
                    contribution_buffer_capacity = contribution_count
                    allocate(buffered_angular_coefficients(contribution_buffer_capacity), stat=storage_status)
                    if (storage_status /= 0) error stop "assemble_hamiltonian_block: cannot allocate buffered_angular_coefficients"
                    allocate(buffered_matrix_positions(contribution_buffer_capacity), stat=storage_status)
                    if (storage_status /= 0) error stop "assemble_hamiltonian_block: cannot allocate buffered_matrix_positions"
                end if
                read (mcp_input_units(mcp_channel)) (file_csf_column,buffered_matrix_positions(contribution_index), &
                    & buffered_angular_coefficients(contribution_index),contribution_index=1,contribution_count)

                ! Store all the contributions from this integral
                do contribution_index = 1, contribution_count
                    sparse_matrix_entry_index = buffered_matrix_positions(contribution_index)
                    wide_sparse_matrix_entry_index = sparse_matrix_entry_index
                    if (wide_sparse_matrix_entry_index > stored_matrix_element_count) then
                        write (error_unit, *) "  Invalid matrix position for the two-electron contribution"
                        write (error_unit, *) "  sparse_matrix_entry_index = ", sparse_matrix_entry_index, &
                            "  stored_matrix_element_count = ", stored_matrix_element_count
                        error stop
                    end if
                    hamiltonian_values(sparse_matrix_entry_index) = hamiltonian_values(sparse_matrix_entry_index) + &
                        & radial_integral_value*buffered_angular_coefficients(contribution_index)
                end do

                read (mcp_input_units(mcp_channel), iostat=io_status) packed_orbital_label, contribution_count
                if (io_status == 0) cycle
                error stop "Cannot read packed_orbital_label and contribution_count for a two-electron integral"
            end do
        end do

        ! Deallocate local storage

        if (associated(buffered_angular_coefficients)) then
            deallocate(buffered_angular_coefficients)
        else
            write(error_unit,'(a)') "assemble_hamiltonian_block: buffered_angular_coefficients is not allocated"
        end if
        if (associated(buffered_matrix_positions)) then
            deallocate(buffered_matrix_positions)
        else
            write(error_unit,'(a)') "assemble_hamiltonian_block: buffered_matrix_positions is not allocated"
        end if

        return
    end subroutine assemble_hamiltonian_block
end module assemble_hamiltonian_block_interface
