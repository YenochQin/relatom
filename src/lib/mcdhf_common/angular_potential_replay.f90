! Recompute diagonal terms and replay unnormalized group sums for one orbital.
module angular_potential_replay
    implicit none (type, external)

    ! Module interface
    private
    public :: replay_potential

contains

    ! Form direct, exchange, and off-diagonal one-electron coefficients for the current orbital.
    subroutine replay_potential(extended_optimal_level, orbital_index, mpi_rank, mpi_process_count, clock, report)
        ! Module dependencies
        use angular_verification, only: log_bits, verification_enabled
        use angular_reader, only: decode_mcp_label
        use angular_contractions, only: contraction_bounds, contracted_labels, contracted_values, on_demand, demand_capacity
        use angular_group_operations, only: group_window, channel_scan, wall_clock, channel_report, &
            start_channel, next_group, skip_group, contract_group
        use sparse_density, only: block_density
        use input_error_handling, only: fail_file_io
        use solver_profile, only: solver_now, solver_profile_enabled, record_solver_stage
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use grasp_parameters,    only: orbital_index_radix
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa, orbital_two_j
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use mcp_file_metadata, only: max_mcp_file_multipole_rank
        use symmetry_block_offsets, only: csf_offsets_by_block
        use scf_iteration_state, only: reserve_potential_coefficients, &
            orbital_occupation_weights, direct_coefficient_count, exchange_coefficient_count, &
            y_potential_coefficient_count, direct_coefficient_capacity, exchange_coefficient_capacity, &
            y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, y_potential_coefficients, &
            direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels

        ! Procedure interfaces
        use csf_density_matrix_element_interface, only: csf_density_matrix_element
        use direct_angular_coefficient_interface, only: direct_angular_coefficient
        use exchange_angular_coefficient_interface, only: exchange_angular_coefficient
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index, mpi_rank, mpi_process_count
        logical, intent(in) :: extended_optimal_level
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        type(channel_scan) :: scan
        type(group_window) :: window
        type(block_density) :: direct_density
        integer :: status

        integer :: one_electron_partner_orbital_index
        integer :: decoded_integral_orbital_indices(4)
        integer :: current_orbital_kappa, current_orbital_two_j, packed_orbital_label_offset, packed_orbital_label_stride, &
            partner_orbital_index, multipole_rank, symmetry_block_index, csf_index, partner_orbital_two_j, &
            maximum_multipole_rank, minimum_multipole_rank, mcp_channel, coefficient_index, &
                & coefficient_symmetry_block_index, packed_integral_label, first_scalar_orbital_index, &
                & packed_potential_label, current_orbital_occurrence_count, integral_orbital_slot, &
                & partner_integral_slot, exchange_source_orbital_index, &
            first_potential_orbital_index, second_potential_orbital_index, matched_orbital_count, first_matching_slot, &
                & second_matching_slot, packed_exchange_label, selected_integral_orbital_index
        integer(int64) :: first_group_index, last_group_index, group_index
        real(real64) :: current_orbital_weight, diagonal_density_sum, direct_potential_coefficient, &
            & exchange_potential_coefficient, contracted_coefficient, potential_setup_start_time

        if (on_demand) then
            allocate(window%positions(demand_capacity),window%values(demand_capacity),stat=status)
            if (status /= 0) call fail_file_io("Replay group",status,"Cannot allocate minimum window")
            direct_density%eol = extended_optimal_level
        end if
        potential_setup_start_time = solver_now()
        direct_coefficient_count = 0
        exchange_coefficient_count = 0
        y_potential_coefficient_count = 0

        current_orbital_kappa = orbital_kappa(orbital_index)
        current_orbital_two_j = orbital_two_j(orbital_index)
        current_orbital_weight = orbital_occupation_weights(orbital_index)

        ! Accumulate direct potential coefficients from the diagonal density.

        packed_orbital_label_offset = 0
        packed_orbital_label_stride = orbital_index_radix*(orbital_index_radix + 1)
        do partner_orbital_index = 1, orbital_count
            packed_orbital_label_offset = packed_orbital_label_offset + packed_orbital_label_stride
            if (partner_orbital_index == orbital_index) then
                maximum_multipole_rank = current_orbital_two_j - 1
            else
                maximum_multipole_rank = 0
            end if
            do multipole_rank = 0, maximum_multipole_rank, 2

                diagonal_density_sum = 0.0_real64
                do symmetry_block_index = 1, symmetry_block_count
                    do csf_index = mpi_rank + 1, csf_counts_by_block(symmetry_block_index), mpi_process_count
                        diagonal_density_sum = diagonal_density_sum + &
                            & csf_density_matrix_element(extended_optimal_level,csf_index,csf_index, &
                            & symmetry_block_index)*direct_angular_coefficient(multipole_rank, &
                            & csf_index + csf_offsets_by_block(symmetry_block_index),orbital_index,&
                            partner_orbital_index)
                    end do
                end do

                if (partner_orbital_index == orbital_index) then
                    direct_potential_coefficient = 2.0_real64*diagonal_density_sum/current_orbital_weight
                else
                    direct_potential_coefficient = diagonal_density_sum/current_orbital_weight
                end if

                ! Keep the locally accumulated contribution, which can differ across ranks.
                y_potential_coefficient_count = y_potential_coefficient_count + 1
                if (y_potential_coefficient_count > y_potential_coefficient_capacity) then
                    call reserve_potential_coefficients(y_potential_coefficient_labels, y_potential_coefficients, &
                        y_potential_coefficient_capacity, y_potential_coefficient_count)
                end if
                y_potential_coefficients(y_potential_coefficient_count) = direct_potential_coefficient
                y_potential_coefficient_labels(y_potential_coefficient_count) = multipole_rank + packed_orbital_label_offset

            end do
        end do

        ! Accumulate exchange potential coefficients from the diagonal density.

        packed_orbital_label_offset = orbital_index_radix*orbital_index
        packed_orbital_label_stride = orbital_index_radix*orbital_index_radix*(orbital_index_radix + 1)
        do partner_orbital_index = 1, orbital_count
            packed_orbital_label_offset = packed_orbital_label_offset + packed_orbital_label_stride
            if (partner_orbital_index == orbital_index) cycle
            partner_orbital_two_j = orbital_two_j(partner_orbital_index)
            if (current_orbital_kappa*orbital_kappa(partner_orbital_index) > 0) then
                minimum_multipole_rank = abs((current_orbital_two_j - partner_orbital_two_j)/2)
            else
                minimum_multipole_rank = abs((current_orbital_two_j - partner_orbital_two_j)/2) + 1
            end if
            maximum_multipole_rank = (current_orbital_two_j + partner_orbital_two_j)/2

            do multipole_rank = minimum_multipole_rank, maximum_multipole_rank, 2

                diagonal_density_sum = 0.0_real64
                do symmetry_block_index = 1, symmetry_block_count
                    do csf_index = mpi_rank + 1, csf_counts_by_block(symmetry_block_index), mpi_process_count
                        diagonal_density_sum = diagonal_density_sum + &
                            & csf_density_matrix_element(extended_optimal_level,csf_index,csf_index, &
                            & symmetry_block_index)*exchange_angular_coefficient(multipole_rank, &
                            & csf_index + csf_offsets_by_block(symmetry_block_index),orbital_index,&
                            partner_orbital_index)
                    end do
                end do

                exchange_potential_coefficient = diagonal_density_sum/current_orbital_weight

                ! Keep the locally accumulated contribution, which can differ across ranks.
                exchange_coefficient_count = exchange_coefficient_count + 1
                if (exchange_coefficient_count > exchange_coefficient_capacity) then
                    call reserve_potential_coefficients(exchange_coefficient_labels, exchange_coefficients, &
                        exchange_coefficient_capacity, exchange_coefficient_count)
                end if
                exchange_coefficients(exchange_coefficient_count) = exchange_potential_coefficient
                exchange_coefficient_labels(exchange_coefficient_count) = multipole_rank + packed_orbital_label_offset
            end do
        end do

        if (solver_profile_enabled()) call record_solver_stage("density_evaluation",0,orbital_index,0, &
            solver_now()-potential_setup_start_time,source="potential")
        ! Replay the one-electron groups in block and label order.
        do coefficient_symmetry_block_index = 1, symmetry_block_count
            call begin_groups(coefficient_symmetry_block_index,31)
            do while (advance_group())
                first_scalar_orbital_index = mod(packed_integral_label,orbital_index_radix)
                partner_orbital_index = packed_integral_label/orbital_index_radix
                if (first_scalar_orbital_index /= orbital_index .and. partner_orbital_index /= orbital_index) then
                    cycle
                end if
                contracted_coefficient = normalized_sum(coefficient_symmetry_block_index,31)

                ! Merge contributions for the same partner orbital across blocks.

                if (first_scalar_orbital_index == orbital_index) then
                    one_electron_partner_orbital_index = partner_orbital_index
                else
                    one_electron_partner_orbital_index = first_scalar_orbital_index
                end if

                if (coefficient_symmetry_block_index > 1) then
                    do coefficient_index = 1, direct_coefficient_count
                        if (direct_orbital_indices(coefficient_index) /= one_electron_partner_orbital_index) cycle
                        direct_coefficients(coefficient_index) = direct_coefficients(coefficient_index) + contracted_coefficient
                        exit
                    end do
                    if (coefficient_index <= direct_coefficient_count) cycle
                end if

                direct_coefficient_count = direct_coefficient_count + 1
                if (direct_coefficient_count > direct_coefficient_capacity) then
                    call reserve_potential_coefficients(direct_orbital_indices, direct_coefficients, &
                        direct_coefficient_capacity, direct_coefficient_count)
                end if
                direct_coefficients(direct_coefficient_count) = contracted_coefficient
                direct_orbital_indices(direct_coefficient_count) = one_electron_partner_orbital_index

            end do
        end do

        ! Accumulate direct and exchange terms in multipole, symmetry-block, and label order.
        do mcp_channel = 32, 32 + max_mcp_file_multipole_rank
            multipole_rank = mcp_channel - 32
            do coefficient_symmetry_block_index = 1, symmetry_block_count
                call begin_groups(coefficient_symmetry_block_index,mcp_channel)
                do while (advance_group())
                    call decode_mcp_label(packed_integral_label,.false.,decoded_integral_orbital_indices)
                    current_orbital_occurrence_count = count(decoded_integral_orbital_indices == orbital_index)
                    if (current_orbital_occurrence_count == 0) cycle
                    contracted_coefficient = normalized_sum(coefficient_symmetry_block_index,mcp_channel)

                    select case (current_orbital_occurrence_count)
                    case (1)

                        ! One matching index: exchange potential contribution

                        packed_potential_label = -911                      ! initialize to an impossible value
                        do integral_orbital_slot = 1, 4
                            if (decoded_integral_orbital_indices(integral_orbital_slot) /= orbital_index) cycle
                            partner_integral_slot = integral_orbital_slot + 2
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            exchange_source_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            partner_integral_slot = integral_orbital_slot + 1
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            first_potential_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            partner_integral_slot = integral_orbital_slot + 3
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            second_potential_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            packed_potential_label = ((exchange_source_orbital_index*orbital_index_radix + &
                                & second_potential_orbital_index)*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + &
                                & multipole_rank
                            exit
                        end do

                        if (packed_potential_label == (-911)) error stop "ithis .EQ. -911"

                        if (coefficient_symmetry_block_index > 1) then
                            do coefficient_index = 1, exchange_coefficient_count
                                if (exchange_coefficient_labels(coefficient_index) /= packed_potential_label) cycle
                                exchange_coefficients(coefficient_index) = exchange_coefficients(coefficient_index) + &
                                    & contracted_coefficient
                                exit
                            end do
                            if (coefficient_index <= exchange_coefficient_count) cycle
                        end if

                        exchange_coefficient_count = exchange_coefficient_count + 1
                        if (exchange_coefficient_count > exchange_coefficient_capacity) then
                            call reserve_potential_coefficients(exchange_coefficient_labels, exchange_coefficients, &
                                exchange_coefficient_capacity, exchange_coefficient_count)
                        end if
                        exchange_coefficients(exchange_coefficient_count) = contracted_coefficient
                        exchange_coefficient_labels(exchange_coefficient_count) = packed_potential_label

                    case (2)

                        ! Two matching indices: either direct or exchange potential
                        ! contribution

                        matched_orbital_count = 0
                        do integral_orbital_slot = 1, 4
                            if (decoded_integral_orbital_indices(integral_orbital_slot) /= orbital_index) cycle
                            if (matched_orbital_count == 0) then
                                first_matching_slot = integral_orbital_slot
                                matched_orbital_count = matched_orbital_count + 1
                            else if (matched_orbital_count == 1) then
                                second_matching_slot = integral_orbital_slot
                                exit
                            end if
                        end do

                        if (second_matching_slot - first_matching_slot == 2) then
                            !    Direct contribution
                            !
                            partner_integral_slot = first_matching_slot + 3
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            second_potential_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            partner_integral_slot = first_matching_slot + 1
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            first_potential_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + multipole_rank

                            if (coefficient_symmetry_block_index > 1) then
                                do coefficient_index = 1, y_potential_coefficient_count
                                    if (y_potential_coefficient_labels(coefficient_index) /= packed_potential_label) cycle
                                    y_potential_coefficients(coefficient_index) = &
                                        & y_potential_coefficients(coefficient_index) + contracted_coefficient + &
                                        & contracted_coefficient
                                    exit
                                end do
                                if (coefficient_index <= y_potential_coefficient_count) cycle
                            end if

                            y_potential_coefficient_count = y_potential_coefficient_count + 1
                            if (y_potential_coefficient_count > y_potential_coefficient_capacity) then
                                call reserve_potential_coefficients(y_potential_coefficient_labels, y_potential_coefficients, &
                                    y_potential_coefficient_capacity, y_potential_coefficient_count)
                            end if
                            y_potential_coefficients(y_potential_coefficient_count) = contracted_coefficient + &
                                & contracted_coefficient
                            y_potential_coefficient_labels(y_potential_coefficient_count) = packed_potential_label

                        else
                            !    Exchange contribution
                            !
                            partner_integral_slot = first_matching_slot + 2
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            exchange_source_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            partner_integral_slot = first_matching_slot + 1
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            first_potential_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            partner_integral_slot = first_matching_slot + 3
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            second_potential_orbital_index = decoded_integral_orbital_indices(partner_integral_slot)
                            packed_potential_label = ((exchange_source_orbital_index*orbital_index_radix + &
                                & second_potential_orbital_index)*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + &
                                & multipole_rank

                            if (coefficient_symmetry_block_index > 1) then
                                do coefficient_index = 1, exchange_coefficient_count
                                    if (exchange_coefficient_labels(coefficient_index) /= packed_potential_label) cycle
                                    exchange_coefficients(coefficient_index) = &
                                        & exchange_coefficients(coefficient_index) + contracted_coefficient + contracted_coefficient
                                    exit
                                end do
                                if (coefficient_index <= exchange_coefficient_count) cycle
                            end if

                            exchange_coefficient_count = exchange_coefficient_count + 1
                            if (exchange_coefficient_count > exchange_coefficient_capacity) then
                                call reserve_potential_coefficients(exchange_coefficient_labels, exchange_coefficients, &
                                    exchange_coefficient_capacity, exchange_coefficient_count)
                            end if
                            exchange_coefficients(exchange_coefficient_count) = contracted_coefficient + contracted_coefficient
                            exchange_coefficient_labels(exchange_coefficient_count) = packed_potential_label

                        end if

                    case (3)

                        ! Three matching indices: direct and exchange potential contributions

                        packed_potential_label = -911
                        packed_exchange_label = -911
                        do integral_orbital_slot = 1, 4
                            if (decoded_integral_orbital_indices(integral_orbital_slot) == orbital_index) cycle
                            selected_integral_orbital_index = decoded_integral_orbital_indices(integral_orbital_slot)
                            second_potential_orbital_index = selected_integral_orbital_index
                            first_potential_orbital_index = orbital_index
                            packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + multipole_rank
                            exchange_source_orbital_index = selected_integral_orbital_index
                            first_potential_orbital_index = orbital_index
                            second_potential_orbital_index = orbital_index
                            packed_exchange_label = ((exchange_source_orbital_index*orbital_index_radix + &
                                & second_potential_orbital_index)*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + &
                                & multipole_rank
                        end do

                        if (packed_potential_label==(-911) .or. packed_exchange_label==(-911)) error stop "ithis2"

                        ! Merge matching direct coefficients.
                        if (coefficient_symmetry_block_index > 1) then
                            do coefficient_index = 1, y_potential_coefficient_count
                                if (y_potential_coefficient_labels(coefficient_index) /= packed_potential_label) cycle
                                y_potential_coefficients(coefficient_index) = &
                                    & y_potential_coefficients(coefficient_index) + contracted_coefficient + contracted_coefficient
                                exit
                            end do
                        end if

                        ! Add a direct contribution if the search found no match.
                        if (coefficient_symmetry_block_index <= 1) coefficient_index = y_potential_coefficient_count + 1
                        if (coefficient_index > y_potential_coefficient_count) then
                            y_potential_coefficient_count = y_potential_coefficient_count + 1
                            if (y_potential_coefficient_count > y_potential_coefficient_capacity) then
                                call reserve_potential_coefficients(y_potential_coefficient_labels, y_potential_coefficients, &
                                    y_potential_coefficient_capacity, y_potential_coefficient_count)
                            end if
                            y_potential_coefficients(y_potential_coefficient_count) = contracted_coefficient + &
                                & contracted_coefficient
                            y_potential_coefficient_labels(y_potential_coefficient_count) = packed_potential_label

                        end if

                        ! Merge matching exchange coefficients.
                        if (coefficient_symmetry_block_index > 1) then
                            do coefficient_index = 1, exchange_coefficient_count
                                if (exchange_coefficient_labels(coefficient_index) /= packed_exchange_label) cycle
                                exchange_coefficients(coefficient_index) = exchange_coefficients(coefficient_index) + &
                                    & contracted_coefficient
                                exit
                            end do
                            if (coefficient_index <= exchange_coefficient_count) cycle
                        end if

                        exchange_coefficient_count = exchange_coefficient_count + 1
                        if (exchange_coefficient_count > exchange_coefficient_capacity) then
                            call reserve_potential_coefficients(exchange_coefficient_labels, exchange_coefficients, &
                                exchange_coefficient_capacity, exchange_coefficient_count)
                        end if
                        exchange_coefficients(exchange_coefficient_count) = contracted_coefficient
                        exchange_coefficient_labels(exchange_coefficient_count) = packed_exchange_label

                    case (4)

                        ! Four matching indices: direct potential contribution

                        second_potential_orbital_index = orbital_index
                        first_potential_orbital_index = orbital_index
                        packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                            & first_potential_orbital_index)*orbital_index_radix + multipole_rank

                        ! Merge matching direct coefficients.
                        if (coefficient_symmetry_block_index > 1) then
                            do coefficient_index = 1, y_potential_coefficient_count
                                if (y_potential_coefficient_labels(coefficient_index) /= packed_potential_label) cycle
                                y_potential_coefficients(coefficient_index) = &
                                    & y_potential_coefficients(coefficient_index) + 4.0_real64*contracted_coefficient
                                exit
                            end do
                            if (coefficient_index <= y_potential_coefficient_count) cycle
                        end if

                        y_potential_coefficient_count = y_potential_coefficient_count + 1
                        if (y_potential_coefficient_count > y_potential_coefficient_capacity) then
                            call reserve_potential_coefficients(y_potential_coefficient_labels, y_potential_coefficients, &
                                y_potential_coefficient_capacity, y_potential_coefficient_count)
                        end if
                        y_potential_coefficients(y_potential_coefficient_count) = 4.0_real64*contracted_coefficient
                        y_potential_coefficient_labels(y_potential_coefficient_count) = packed_potential_label

                    end select

                end do
            end do
        end do
        if (verification_enabled) then
            do coefficient_index = 1, direct_coefficient_count
                call log_bits("DA",orbital_index,0,coefficient_index,int(direct_orbital_indices(coefficient_index), &
                    & int64),direct_coefficients(coefficient_index))
            end do
            do coefficient_index = 1, y_potential_coefficient_count
                call log_bits("YA",orbital_index,0,coefficient_index, &
                    & int(y_potential_coefficient_labels(coefficient_index),int64),y_potential_coefficients(coefficient_index))
            end do
            do coefficient_index = 1, exchange_coefficient_count
                call log_bits("XA",orbital_index,0,coefficient_index, &
                    & int(exchange_coefficient_labels(coefficient_index),int64),exchange_coefficients(coefficient_index))
            end do
        end if

    contains

        subroutine begin_groups(block_index, mcp_channel_index)
            integer, intent(in) :: block_index, mcp_channel_index
            csf_count = csf_counts_by_block(block_index)
            if (on_demand) then
                direct_density%block = block_index
                call start_channel(scan,block_index,mcp_channel_index,clock)
                scan%density_mode = "demand"
                return
            end if
            call contraction_bounds(block_index,mcp_channel_index,first_group_index,last_group_index)
            group_index = first_group_index-1
        end subroutine begin_groups

        logical function advance_group() result(has_next_group)
            integer :: orbitals(4)
            if (on_demand) then
                do while (next_group(scan,orbitals,clock))
                    if (any(orbitals == orbital_index)) then
                        packed_integral_label = scan%group%label
                        has_next_group = .true.
                        return
                    end if
                    call skip_group(scan,clock)
                end do
                call report("contraction",orbital_index,scan)
                has_next_group = .false.
                return
            end if
            group_index = group_index + 1
            has_next_group = group_index <= last_group_index
            if (has_next_group) packed_integral_label = contracted_labels(group_index)
        end function advance_group

        real(real64) function normalized_sum(block_index, mcp_channel_index) result(normalized_group_coefficient)
            integer, intent(in) :: block_index, mcp_channel_index
            if (on_demand) then
                call contract_group(scan,window,direct_density,clock,normalized_group_coefficient)
            else
                normalized_group_coefficient = contracted_values(group_index)
            end if
            if (verification_enabled) call log_bits("group",orbital_index,block_index,mcp_channel_index, &
                & int(packed_integral_label,int64),normalized_group_coefficient)
            normalized_group_coefficient = 0.5_real64*normalized_group_coefficient/current_orbital_weight
            if (verification_enabled) call log_bits("normalized",orbital_index,block_index,mcp_channel_index, &
                int(packed_integral_label,int64),normalized_group_coefficient)
        end function normalized_sum
    end subroutine replay_potential
end module angular_potential_replay
