! Build one symmetry block of the CI Hamiltonian from angular and radial integrals.
module assemble_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_hamiltonian_block
contains

    subroutine assemble_hamiltonian_block(symmetry_block_index, mpi_rank, mpi_process_count)
        ! Module dependencies
        use angular_solver_input, only: angular_input, angular_group
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use grasp_parameters,    only: orbital_index_radix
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
        use solver_profile, only: solver_now, record_solver_stage, solver_profile_enabled
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: mpi_rank, mpi_process_count

        ! Local constants

        ! Local declarations
        integer :: storage_status
        integer(int64) :: diagonal_element_index
        integer :: block_csf_offset, orbital_index, csf_index, csf_orbital_occupation, highest_relevant_multipole_rank, &
            & multipole_rank, same_orbital_rank_limit, partner_orbital_index, &
            & first_orbital_two_j, second_orbital_two_j, minimum_exchange_rank&
            , maximum_exchange_rank, window, &
                & packed_orbital_label, &
            mcp_channel, orbital_d, orbital_c
        real(real64) :: diagonal_one_electron_integral, angular_coefficient, same_orbital_monopole_integral, &
            & same_orbital_direct_integral, distinct_orbital_monopole_integral, exchange_radial_integral, radial_integral_value
        logical :: radial_integral_evaluated
        real(real64) :: stage_started, payload_seconds, radial_seconds, accumulate_seconds, decode_seconds
        integer(int64) :: payload_records, payload_bytes, radial_records, accumulate_records, decode_records
        type(angular_group) :: group
        integer(int64) :: group_index
        real(real64), allocatable :: buffered_angular_coefficients(:)
        integer, allocatable :: buffered_matrix_positions(:)
        !
        !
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

        window = angular_input%file%header%segment_capacity
        allocate(buffered_matrix_positions(window),buffered_angular_coefficients(window),stat=storage_status)
        if (storage_status /= 0) error stop "Cannot allocate angular matrix window"

        ! Accumulate one-electron terms that require MCP coefficients

        ! Loop over non-zero labels which have non-zero elements

        payload_seconds = 0.0_real64
        radial_seconds = 0.0_real64
        accumulate_seconds = 0.0_real64
        decode_seconds = 0.0_real64
        payload_records = 0_int64
        payload_bytes = 0_int64
        radial_records = 0_int64
        accumulate_records = 0_int64
        decode_records = 0_int64
        group_index = 0
        do while (angular_input%get_group(31,group_index,group))
            packed_orbital_label = group%label

            ! decode the label of I(ab)
            if (solver_profile_enabled()) stage_started = solver_now()
            orbital_index = mod(packed_orbital_label,orbital_index_radix)
            partner_orbital_index = packed_orbital_label/orbital_index_radix
            if (solver_profile_enabled()) then
                decode_seconds = decode_seconds + solver_now() - stage_started
                decode_records = decode_records + 1_int64
            end if

            ! Compute radial integral I(ab)
            if (solver_profile_enabled()) stage_started = solver_now()
            radial_integral_value = integrate_one_electron_radial(orbital_index,partner_orbital_index,0)
            if (solver_profile_enabled()) then
                radial_seconds = radial_seconds + solver_now() - stage_started
                radial_records = radial_records + 1_int64
            end if

            call accumulate_group()

        end do
        if (solver_profile_enabled()) then
            call record_solver_stage("matrix_decode", symmetry_block_index, 0, 31, decode_seconds, decode_records, &
                0_int64, source="matrix")
            call record_solver_stage("matrix_radial_integral", symmetry_block_index, 0, 31, radial_seconds, &
                radial_records, 0_int64, source="matrix")
            call record_solver_stage("matrix_payload_read", symmetry_block_index, 0, 31, payload_seconds, &
                payload_records, payload_bytes, source="matrix")
            call record_solver_stage("matrix_accumulation", symmetry_block_index, 0, 31, accumulate_seconds, &
                accumulate_records, 0_int64, source="matrix")
        end if

        ! Accumulate two-electron terms that require MCP coefficients

        do mcp_channel = 32, 32 + max_mcp_file_multipole_rank
            multipole_rank = mcp_channel - 32
            payload_seconds = 0.0_real64
            radial_seconds = 0.0_real64
            accumulate_seconds = 0.0_real64
            decode_seconds = 0.0_real64
            payload_records = 0_int64
            payload_bytes = 0_int64
            radial_records = 0_int64
            accumulate_records = 0_int64
            decode_records = 0_int64

            ! Loop over non-zero labels which have non-zero elements

            group_index = 0
            do while (angular_input%get_group(mcp_channel,group_index,group))
                packed_orbital_label = group%label

                ! Unpack the orbital indices of R^k(abcd).
                if (solver_profile_enabled()) stage_started = solver_now()
                orbital_d = mod(packed_orbital_label,orbital_index_radix)
                packed_orbital_label = packed_orbital_label/orbital_index_radix
                partner_orbital_index = mod(packed_orbital_label,orbital_index_radix)
                packed_orbital_label = packed_orbital_label/orbital_index_radix
                orbital_c = mod(packed_orbital_label,orbital_index_radix)
                orbital_index = packed_orbital_label/orbital_index_radix
                if (solver_profile_enabled()) then
                    decode_seconds = decode_seconds + solver_now() - stage_started
                    decode_records = decode_records + 1_int64
                end if

                ! Compute radial integral
                if (solver_profile_enabled()) stage_started = solver_now()
                radial_integral_value = calculate_slater_radial_integral(orbital_index,partner_orbital_index,orbital_c, &
                    & orbital_d,multipole_rank)
                if (solver_profile_enabled()) then
                    radial_seconds = radial_seconds + solver_now() - stage_started
                    radial_records = radial_records + 1_int64
                end if

                call accumulate_group()

            end do
            if (solver_profile_enabled()) then
                call record_solver_stage("matrix_decode", symmetry_block_index, 0, mcp_channel, decode_seconds, &
                    decode_records, 0_int64, source="matrix")
                call record_solver_stage("matrix_radial_integral", symmetry_block_index, 0, mcp_channel, radial_seconds, &
                    radial_records, 0_int64, source="matrix")
                call record_solver_stage("matrix_payload_read", symmetry_block_index, 0, mcp_channel, payload_seconds, &
                    payload_records, payload_bytes, source="matrix")
                call record_solver_stage("matrix_accumulation", symmetry_block_index, 0, mcp_channel, accumulate_seconds, &
                    accumulate_records, 0_int64, source="matrix")
            end if
        end do

    contains
        ! Evaluate the radial integral once outside this loop, even across segments.
        subroutine accumulate_group()
            integer(int64) :: done, previous_bytes
            integer :: n, item, position
            done = 0
            do while (done < group%count)
                n = int(min(int(window,int64),group%count-done))
                previous_bytes = angular_input%payload_bytes
                if (solver_profile_enabled()) stage_started = solver_now()
                call angular_input%read_values(group%offset+done,buffered_matrix_positions(:n),buffered_angular_coefficients(:n))
                if (solver_profile_enabled()) then
                    payload_seconds = payload_seconds + solver_now() - stage_started
                    payload_records = payload_records+n
                    payload_bytes = payload_bytes+(angular_input%payload_bytes-previous_bytes)
                    stage_started = solver_now()
                end if
                do item = 1, n
                    position = buffered_matrix_positions(item)
                    hamiltonian_values(position) = hamiltonian_values(position) + &
                        radial_integral_value*buffered_angular_coefficients(item)
                end do
                if (solver_profile_enabled()) then
                    accumulate_seconds = accumulate_seconds + solver_now() - stage_started
                    accumulate_records = accumulate_records+n
                end if
                done = done+n
            end do
        end subroutine
    end subroutine assemble_hamiltonian_block
end module assemble_hamiltonian_block_interface
