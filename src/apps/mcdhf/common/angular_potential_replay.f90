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
        use angular_contractions, only: scan_sample,begin_scan,finish_scan,replay_index,density_epoch
        use potential_group_index, only: da,ya,xa
        use potential_index_profile, only: potential_sample,potential_tick
        use angular_group_operations, only: wall_clock,channel_report,scan_window_block,window_result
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
        logical :: direct_scan,requested(orbital_count)
        type(window_result) :: window_sums
        logical, intent(in) :: extended_optimal_level
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        type(scan_sample) :: sample
        type(potential_sample) :: stats
        logical :: indexed
        integer :: bitmap_column,diagonal_y,diagonal_x
        integer(int64) :: setup_started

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
        indexed=.not.direct_scan .and. allocated(replay_index%slots)
        bitmap_column=0
        if (.not.direct_scan) bitmap_column=replay_index%column(orbital_index)
        if (direct_scan) then
            requested=.false.
            requested(orbital_index)=.true.
        end if
        if (present(group_sums)) group_sums = 0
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
        call stats%begin(density_epoch,.not.direct_scan)
        if (indexed) then
            replay_index%slots(:orbital_count)=0
            call replay_index%lookup%observe_prefix(4_int64*orbital_count)
        end if
        diagonal_y=y_potential_coefficient_count
        diagonal_x=exchange_coefficient_count
        do coefficient_symmetry_block_index = 1, symmetry_block_count
            call begin_groups(coefficient_symmetry_block_index,31,report)
            do while (selected_group(.true.))
                contracted_coefficient = normalized_sum(coefficient_symmetry_block_index,31)

                ! Merge contributions for the same partner orbital across blocks.

                if (first_scalar_orbital_index == orbital_index) then
                    one_electron_partner_orbital_index = partner_orbital_index
                else
                    one_electron_partner_orbital_index = first_scalar_orbital_index
                end if

                if (coefficient_symmetry_block_index > 1) then
                    coefficient_index=matching_index(da,one_electron_partner_orbital_index, &
                        direct_orbital_indices,direct_coefficient_count)
                    if (coefficient_index>0) then
                        direct_coefficients(coefficient_index) = direct_coefficients(coefficient_index) + contracted_coefficient
                        cycle
                    end if
                end if

                direct_coefficient_count = direct_coefficient_count + 1
                if (direct_coefficient_count > direct_coefficient_capacity) then
                    call reserve_potential_coefficients(direct_orbital_indices, direct_coefficients, &
                        direct_coefficient_capacity, direct_coefficient_count)
                end if
                direct_coefficients(direct_coefficient_count) = contracted_coefficient
                direct_orbital_indices(direct_coefficient_count) = one_electron_partner_orbital_index
                if (indexed) call replay_index%remember(da,one_electron_partner_orbital_index,direct_coefficient_count)

            end do
        end do

        ! Accumulate direct and exchange terms in multipole, symmetry-block, and label order.
        do mcp_channel = 32, 32 + angular_input%file%header%max_multipole_rank
            multipole_rank = mcp_channel - 32
            if (indexed) then
                if (stats%timed) setup_started=potential_tick()
                if (diagonal_x>0) then
                    call replay_index%start_channel(multipole_rank,y_potential_coefficient_labels(:diagonal_y), &
                        exchange_coefficient_labels(:diagonal_x))
                else
                    call replay_index%start_channel(multipole_rank,y_potential_coefficient_labels(:diagonal_y),[integer ::])
                end if
                if (stats%timed) stats%setup_ticks=stats%setup_ticks+(potential_tick()-setup_started)
            end if
            do coefficient_symmetry_block_index = 1, symmetry_block_count
                call begin_groups(coefficient_symmetry_block_index,mcp_channel,report)
                do while (selected_group(.false.))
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

                            call add_direct(.false.)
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

                        call add_direct(.false.)

                    case (4)

                        ! Four matching indices: direct potential contribution

                        second_potential_orbital_index = orbital_index
                        first_potential_orbital_index = orbital_index
                        packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                            & first_potential_orbital_index)*orbital_index_radix + multipole_rank

                        call add_direct(.true.)
                    end select

                end do
            end do
        end do
        if (present(density_flips) .or. present(group_sums)) then
            call finish_scan(sample,orbital_index,"phase")
        else if (direct_scan) then
            call finish_scan(sample,orbital_index,"replay")
        else
            if (stats%active) then
                stats%elapsed=potential_tick()-stats%started
                stats%appended=[direct_coefficient_count,y_potential_coefficient_count-diagonal_y, &
                    exchange_coefficient_count-diagonal_x]
            end if
            call finish_scan(sample,orbital_index,"table")
            call stats%report(density_epoch,mpi_rank,orbital_index,replay_index)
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

        ! Time selection by runs of skipped groups, avoiding a clock read for every rejection.
        logical function selected_group(one_electron) result(selected)
            logical, intent(in) :: one_electron
            integer(int64) :: started
            if (stats%timed) started=potential_tick()
            selected=.false.
            do while (advance_group())
                if (stats%active) stats%examined=stats%examined+1
                if (one_electron) then
                    first_scalar_orbital_index=mod(packed_integral_label,orbital_index_radix)
                    partner_orbital_index=packed_integral_label/orbital_index_radix
                    if (first_scalar_orbital_index/=orbital_index .and. partner_orbital_index/=orbital_index) cycle
                else
                    call decode_mcp_label(packed_integral_label,.false.,decoded_integral_orbital_indices)
                    current_orbital_occurrence_count=count(decoded_integral_orbital_indices==orbital_index)
                    if (current_orbital_occurrence_count==0) cycle
                end if
                selected=.true.
                if (stats%active) stats%selected=stats%selected+1
                exit
            end do
            if (stats%timed) stats%select_ticks=stats%select_ticks+(potential_tick()-started)
        end function

        ! Lists retain their insertion order, including duplicate entries. On a hit the
        ! first matching subscript also gives the exact comparison count of the old search.
        integer function matching_index(kind,label,labels,n) result(position)
            integer, intent(in) :: kind,label,n
            integer, allocatable, intent(in) :: labels(:)
            integer :: i
            integer(int64) :: started
            if (stats%timed) started=potential_tick()
            if (indexed) then
                position=replay_index%find(kind,label)
            else
                position=0
                do i=1,n
                    if (labels(i)/=label) cycle
                    position=i
                    exit
                end do
            end if
            if (stats%timed) stats%search_ticks(kind)=stats%search_ticks(kind)+(potential_tick()-started)
            if (stats%timed .and. indexed .and. position/=0) then
                if (position<1 .or. position>n) call fail_file_io("Potential index",0,"Invalid coefficient index")
                if (labels(position)/=label) call fail_file_io("Potential index",0,"Wrong coefficient label")
            end if
            if (stats%active) then
                stats%searches(kind)=stats%searches(kind)+1
                if (position>0) stats%hits(kind)=stats%hits(kind)+1
                stats%equivalent(kind)=stats%equivalent(kind)+merge(position,n,position>0)
            end if
        end function

        subroutine add_direct(four_matches)
            logical, intent(in) :: four_matches
            integer :: i
            if (coefficient_symmetry_block_index>1) then
                i=matching_index(ya,packed_potential_label,y_potential_coefficient_labels,y_potential_coefficient_count)
                if (i>0) then
                    if (four_matches) then
                        y_potential_coefficients(i)=y_potential_coefficients(i)+4.0_real64*contracted_coefficient
                    else
                        ! Keep both additions in the original order.
                        y_potential_coefficients(i)=y_potential_coefficients(i)+contracted_coefficient+contracted_coefficient
                    end if
                    return
                end if
            end if
            y_potential_coefficient_count=y_potential_coefficient_count+1
            i=y_potential_coefficient_count
            if (i>y_potential_coefficient_capacity) then
                call reserve_potential_coefficients(y_potential_coefficient_labels,y_potential_coefficients, &
                    y_potential_coefficient_capacity,i)
            end if
            if (four_matches) then
                y_potential_coefficients(i)=4.0_real64*contracted_coefficient
            else
                y_potential_coefficients(i)=contracted_coefficient+contracted_coefficient
            end if
            y_potential_coefficient_labels(i)=packed_potential_label
            if (indexed) call replay_index%remember(ya,packed_potential_label,i)
        end subroutine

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
                index=matching_index(xa,label,exchange_coefficient_labels,exchange_coefficient_count)
                if (index>0) then
                    exchange_coefficients(index) = exchange_coefficients(index) + contracted_coefficient
                    return
                end if
            end if
            exchange_coefficient_count = exchange_coefficient_count + 1
            if (exchange_coefficient_count > exchange_coefficient_capacity) then
                call reserve_potential_coefficients(exchange_coefficient_labels, exchange_coefficients, &
                    exchange_coefficient_capacity, exchange_coefficient_count)
            end if
            exchange_coefficients(exchange_coefficient_count) = contracted_coefficient
            exchange_coefficient_labels(exchange_coefficient_count) = label
            if (indexed) call replay_index%remember(xa,label,exchange_coefficient_count)
        end subroutine add_exchange

        subroutine begin_groups(block_index, mcp_channel_index, report_channel)
            integer, intent(in) :: block_index, mcp_channel_index
            procedure(channel_report) :: report_channel

            csf_count = csf_counts_by_block(block_index)
            if (direct_scan) then
                call scan_window_block(block_index,orbital_index,window_sums,clock,report_channel,max(1,demand_capacity), &
                    eol=extended_optimal_level,required=requested,only_channel=mcp_channel_index, &
                    flips=density_flips,absolute=present(group_sums))
                group_index=angular_input%current%channel_offsets(mcp_channel_index-30)
                last_group_index=angular_input%current%channel_offsets(mcp_channel_index-29)
                return
            end if
            call contraction_bounds(block_index,mcp_channel_index,first_group_index,last_group_index)
            group_index = first_group_index-1
        end subroutine begin_groups

        logical function advance_group() result(has_next_group)

            if (direct_scan) then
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
            if (bitmap_column>0) then
                has_next_group=replay_index%next_match(bitmap_column,group_index,last_group_index)
            else
                group_index = group_index + 1
                has_next_group = group_index <= last_group_index
            end if
            if (has_next_group) packed_integral_label = contracted_labels(group_index)
        end function advance_group

        real(real64) function normalized_sum(block_index, mcp_channel_index) result(normalized_group_coefficient)
            integer, intent(in) :: block_index, mcp_channel_index
            integer :: channel
            integer(int64) :: started
            if (stats%timed) started=potential_tick()
            if (direct_scan) then
                normalized_group_coefficient=window_sums%values(group_index)
                if (present(group_sums)) then
                    channel=merge(1,2,mcp_channel_index==31)
                    group_sums(:,channel)=group_sums(:,channel)+ &
                        [normalized_group_coefficient,window_sums%absolute(group_index)]
                end if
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
            if (stats%timed) stats%normalization_ticks=stats%normalization_ticks+(potential_tick()-started)
        end function normalized_sum
    end subroutine replay_potential
end module angular_potential_replay
