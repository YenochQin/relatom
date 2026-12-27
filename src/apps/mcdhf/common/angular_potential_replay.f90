! Recompute diagonal terms and replay unnormalized group sums for one orbital.
module angular_potential_replay
    use radial_status, only: positive_finite
    implicit none (type, external)

    ! Module interface
    private
    public :: replay_potential

contains

    ! Form direct, exchange, and off-diagonal one-electron coefficients for the current orbital.
    subroutine replay_potential(extended_optimal_level, orbital_index, mpi_rank, mpi_process_count, clock, report, &
        density_flips,group_sums)
        ! Module dependencies
        use angular_verification, only: log_bits, verification_enabled
        use angular_reader, only: decode_mcp_label
        use angular_contractions, only: contraction_bounds, contracted_labels, contracted_values, on_demand, demand_capacity
        use angular_contractions, only: scan_sample,begin_scan,finish_scan
        use angular_group_operations, only: group_window, channel_scan, wall_clock, channel_report, &
            start_channel, next_group, skip_group, contract_group
        use angular_group_operations, only: scan_window_block,window_result
        use sparse_density, only: block_density
        use input_error_handling, only: fail_file_io
        use solver_profile, only: solver_now, solver_profile_enabled, record_solver_stage
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use grasp_parameters,    only: orbital_index_radix
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa, orbital_two_j
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use angular_solver_input, only: angular_input
        use symmetry_block_offsets, only: csf_offsets_by_block
        use potential_coefficient_storage, only: reserve_potential_coefficients
        use scf_iteration_state, only: orbital_occupation_weights, direct_coefficient_count, exchange_coefficient_count, &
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
        integer, optional, intent(in) :: density_flips(2)
        real(real64), optional, intent(out) :: group_sums(2,2)
        logical :: direct_scan,window_replay,requested(orbital_count)
        type(window_result) :: window_sums
        logical, intent(in) :: extended_optimal_level
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        type(channel_scan) :: scan
        type(scan_sample) :: sample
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
                & partner_integral_slot, &
            first_potential_orbital_index, second_potential_orbital_index, first_matching_slot, &
                & second_matching_slot, selected_integral_orbital_index
        integer(int64) :: first_group_index, last_group_index, group_index
        real(real64) :: current_orbital_weight, diagonal_density_sum, direct_potential_coefficient, &
            & exchange_potential_coefficient, contracted_coefficient, potential_setup_start_time

        ! Phase probes always reread the local groups. Never consume a
        ! contraction table built for a different phase convention.
        direct_scan = on_demand.or.present(density_flips).or.present(group_sums)
        window_replay=direct_scan .and. angular_input%file%header%order_kind/=1
        if (window_replay) then
            requested=.false.
            requested(orbital_index)=.true.
        end if
        if (present(density_flips)) direct_density%phase_orbitals = density_flips
        if (present(group_sums)) group_sums = 0
        if (direct_scan .and. .not.window_replay) then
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
        if (.not.positive_finite(current_orbital_weight)) error stop "Invalid potential occupation"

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
        call begin_scan(sample)
        do coefficient_symmetry_block_index = 1, symmetry_block_count
            call begin_groups(coefficient_symmetry_block_index,31,report)
            do while (advance_group(report))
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
        do mcp_channel = 32, 32 + angular_input%file%header%max_multipole_rank
            multipole_rank = mcp_channel - 32
            do coefficient_symmetry_block_index = 1, symmetry_block_count
                call begin_groups(coefficient_symmetry_block_index,mcp_channel,report)
                do while (advance_group(report))
                    call decode_mcp_label(packed_integral_label,.false.,decoded_integral_orbital_indices)
                    current_orbital_occurrence_count = count(decoded_integral_orbital_indices == orbital_index)
                    if (current_orbital_occurrence_count == 0) cycle
                    contracted_coefficient = normalized_sum(coefficient_symmetry_block_index,mcp_channel)

                    select case (current_orbital_occurrence_count)
                    case (1)
                        call add_exchange(findloc(decoded_integral_orbital_indices,orbital_index,dim=1))

                    case (2)

                        ! Two matching indices: either direct or exchange potential
                        ! contribution

                        first_matching_slot = findloc(decoded_integral_orbital_indices,orbital_index,dim=1)
                        second_matching_slot = findloc(decoded_integral_orbital_indices,orbital_index,dim=1,back=.true.)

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
                            ! Each radial pair supplies its own partner and the other pair supplies Y.
                            call add_exchange(first_matching_slot)
                            call add_exchange(second_matching_slot)
                        end if

                    case (3)

                        ! Three matching indices: direct and exchange potential contributions

                        packed_potential_label = -911
                        do integral_orbital_slot = 1, 4
                            if (decoded_integral_orbital_indices(integral_orbital_slot) == orbital_index) cycle
                            selected_integral_orbital_index = decoded_integral_orbital_indices(integral_orbital_slot)
                            second_potential_orbital_index = selected_integral_orbital_index
                            first_potential_orbital_index = orbital_index
                            packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + multipole_rank
                            call add_exchange(mod(integral_orbital_slot+1,4)+1)
                        end do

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
        if (present(density_flips) .or. present(group_sums)) then
            call finish_scan(sample,orbital_index,"phase")
        else if (direct_scan) then
            call finish_scan(sample,orbital_index,"replay")
        else
            call finish_scan(sample,orbital_index,"table")
        end if
        if (verification_enabled.and..not.present(density_flips)) then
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

        subroutine add_exchange(slot)
            integer, intent(in) :: slot
            integer :: source, first, second, label, index

            source = decoded_integral_orbital_indices(mod(slot+1,4)+1)
            first = decoded_integral_orbital_indices(mod(slot,4)+1)
            second = decoded_integral_orbital_indices(mod(slot+2,4)+1)
            ! With two matches on opposite pairs, Y contains the target and
            ! the other partner. Put the target first as in diagonal exchange.
            if (current_orbital_occurrence_count == 2 .and. first /= orbital_index) then
                second = first
                first = orbital_index
            end if
            label = ((source*orbital_index_radix + second)*orbital_index_radix + first)*orbital_index_radix + multipole_rank

            if (coefficient_symmetry_block_index > 1 .or. current_orbital_occurrence_count == 2) then
                do index = 1, exchange_coefficient_count
                    if (exchange_coefficient_labels(index) /= label) cycle
                    exchange_coefficients(index) = exchange_coefficients(index) + contracted_coefficient
                    return
                end do
            end if
            exchange_coefficient_count = exchange_coefficient_count + 1
            if (exchange_coefficient_count > exchange_coefficient_capacity) then
                call reserve_potential_coefficients(exchange_coefficient_labels, exchange_coefficients, &
                    exchange_coefficient_capacity, exchange_coefficient_count)
            end if
            exchange_coefficients(exchange_coefficient_count) = contracted_coefficient
            exchange_coefficient_labels(exchange_coefficient_count) = label
        end subroutine add_exchange

        subroutine begin_groups(block_index, mcp_channel_index, report_channel)
            integer, intent(in) :: block_index, mcp_channel_index
            procedure(channel_report) :: report_channel

            csf_count = csf_counts_by_block(block_index)
            if (window_replay) then
                call scan_window_block(block_index,orbital_index,window_sums,clock,report_channel,max(1,demand_capacity), &
                    eol=extended_optimal_level,required=requested,only_channel=mcp_channel_index, &
                    flips=density_flips,absolute=present(group_sums))
                group_index=angular_input%current%channel_offsets(mcp_channel_index-30)
                last_group_index=angular_input%current%channel_offsets(mcp_channel_index-29)
                return
            end if
            if (direct_scan) then
                direct_density%block = block_index
                call start_channel(scan,block_index,mcp_channel_index,clock)
                scan%density_mode = "demand"
                return
            end if
            call contraction_bounds(block_index,mcp_channel_index,first_group_index,last_group_index)
            group_index = first_group_index-1
        end subroutine begin_groups

        logical function advance_group(report_channel) result(has_next_group)
            procedure(channel_report) :: report_channel
            integer :: orbitals(4)

            if (window_replay) then
                has_next_group=.false.
                do while (group_index<last_group_index)
                    group_index=group_index+1
                    if (.not.window_sums%selected(group_index)) cycle
                    packed_integral_label=angular_input%current%labels(group_index)
                    has_next_group=.true.
                    exit
                end do
                return
            end if
            if (direct_scan) then
                do while (next_group(scan,orbitals,clock))
                    if (any(orbitals == orbital_index)) then
                        packed_integral_label = scan%group%label
                        has_next_group = .true.
                        return
                    end if
                    call skip_group(scan,clock)
                end do
                call report_channel("contraction",orbital_index,scan)
                has_next_group = .false.
                return
            end if
            group_index = group_index + 1
            has_next_group = group_index <= last_group_index
            if (has_next_group) packed_integral_label = contracted_labels(group_index)
        end function advance_group

        real(real64) function normalized_sum(block_index, mcp_channel_index) result(normalized_group_coefficient)
            integer, intent(in) :: block_index, mcp_channel_index
            real(real64) :: absolute_sum
            integer :: channel
            if (window_replay) then
                normalized_group_coefficient=window_sums%values(group_index)
                if (present(group_sums)) then
                    channel=merge(1,2,mcp_channel_index==31)
                    group_sums(:,channel)=group_sums(:,channel)+ &
                        [normalized_group_coefficient,window_sums%absolute(group_index)]
                end if
            else if (present(group_sums)) then
                call contract_group(scan,window,direct_density,clock,normalized_group_coefficient,absolute_sum)
                channel = merge(1,2,mcp_channel_index==31)
                group_sums(:,channel) = group_sums(:,channel)+[normalized_group_coefficient,absolute_sum]
            else if (direct_scan) then
                call contract_group(scan,window,direct_density,clock,normalized_group_coefficient)
            else
                normalized_group_coefficient = contracted_values(group_index)
            end if
            if (verification_enabled.and..not.present(density_flips)) &
                call log_bits("group",orbital_index,block_index,mcp_channel_index, &
                & int(packed_integral_label,int64),normalized_group_coefficient)
            normalized_group_coefficient = 0.5_real64*normalized_group_coefficient/current_orbital_weight
            if (verification_enabled.and..not.present(density_flips)) &
                call log_bits("normalized",orbital_index,block_index,mcp_channel_index, &
                int(packed_integral_label,int64),normalized_group_coefficient)
        end function normalized_sum
    end subroutine replay_potential
end module angular_potential_replay
