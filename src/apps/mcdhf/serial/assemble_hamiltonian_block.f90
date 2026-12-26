! Build one symmetry block of the CI Hamiltonian from angular and radial integrals.
module assemble_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_hamiltonian_block
contains

    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count)
        ! Module dependencies
        use angular_solver_input, only: angular_input
        use angular_group_operations, only: add_angular_matrix
        use serial_angular_profile, only: profile_channel
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage, only: hamiltonian_values, stored_segment_end_offsets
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
        use solver_profile, only: solver_now, record_solver_stage, solver_profile_enabled
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: mpi_rank, mpi_process_count

        ! Local declarations
        integer(int64) :: diagonal_element_index
        integer :: block_csf_offset, orbital_index, csf_index, csf_orbital_occupation, highest_relevant_multipole_rank, &
            & multipole_rank, same_orbital_rank_limit, partner_orbital_index, &
            & first_orbital_two_j, second_orbital_two_j, minimum_exchange_rank, maximum_exchange_rank
        real(real64) :: diagonal_one_electron_integral, angular_coefficient, same_orbital_monopole_integral, &
            & same_orbital_direct_integral, distinct_orbital_monopole_integral, exchange_radial_integral
        logical :: radial_integral_evaluated
        real(real64) :: stage_started

        block_csf_offset = csf_offsets_by_block(symmetry_block_index)
        stage_started = solver_now()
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
        if (solver_profile_enabled()) call record_solver_stage("matrix_diagonal_terms", symmetry_block_index, 0, 0, &
            solver_now()-stage_started, source="matrix")

        call add_angular_matrix(symmetry_block_index,hamiltonian_values,angular_input%file%header%segment_capacity, &
            solver_now,profile_channel)
    end subroutine assemble_hamiltonian_block
end module assemble_hamiltonian_block_interface
