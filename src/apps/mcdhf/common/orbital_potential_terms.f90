module orbital_potential_terms
    use radial_status, only: positive_finite
    use exchange_angular_coefficient_interface, only: exchange_angular_coefficient
    use potential_channels, only: potential_cursor
    use angular_contractions, only: replay_index
    use potential_group_index, only: da,ya,xa
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,    only: orbital_index_radix
    use orbital_csf_basis, only: orbital_count, orbital_kappa, orbital_two_j
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
    use angular_solver_input, only: angular_input
    use symmetry_block_offsets, only: csf_offsets_by_block
    use potential_coefficient_storage, only: reserve_potential_coefficients
    use scf_iteration_state, only: orbital_occupation_weights, direct_coefficient_count, exchange_coefficient_count, &
        y_potential_coefficient_count, direct_coefficient_capacity, exchange_coefficient_capacity, &
        y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, y_potential_coefficients, &
        direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels

    use csf_density_matrix_element_interface, only: csf_density_matrix_element
    use direct_angular_coefficient_interface, only: direct_angular_coefficient
    implicit none (type, external)
    private
    public :: diagonal_terms, add_groups
contains
    subroutine diagonal_terms(extended_optimal_level,orbital_index,mpi_rank,mpi_process_count,current_orbital_weight)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index,mpi_rank,mpi_process_count
        real(real64), intent(out) :: current_orbital_weight
        integer :: current_orbital_kappa,current_orbital_two_j,packed_orbital_label_offset,packed_orbital_label_stride
        integer :: partner_orbital_index,multipole_rank,symmetry_block_index,csf_index,partner_orbital_two_j
        integer :: maximum_multipole_rank,minimum_multipole_rank
        real(real64) :: diagonal_density_sum,direct_potential_coefficient,exchange_potential_coefficient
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

    end subroutine

    subroutine add_groups(cursor,diagonal_y,diagonal_x)
        type(potential_cursor), intent(inout) :: cursor
        integer, intent(in) :: diagonal_y,diagonal_x
        integer :: one_electron_partner_orbital_index, multipole_rank, mcp_channel, coefficient_index
        integer :: coefficient_symmetry_block_index,packed_potential_label,integral_orbital_slot,partner_integral_slot
        integer :: first_potential_orbital_index,second_potential_orbital_index,first_matching_slot,second_matching_slot
        integer :: selected_integral_orbital_index
        real(real64) :: contracted_coefficient
        do coefficient_symmetry_block_index = 1, symmetry_block_count
            call cursor%begin_groups(coefficient_symmetry_block_index,31)
            do while (cursor%selected_group(.true.))
                contracted_coefficient = cursor%normalized_sum()

                ! Merge contributions for the same partner orbital across blocks.

                if (cursor%first == cursor%orbital) then
                    one_electron_partner_orbital_index = cursor%partner
                else
                    one_electron_partner_orbital_index = cursor%first
                end if

                if (coefficient_symmetry_block_index > 1) then
                    coefficient_index=cursor%matching_index(da,one_electron_partner_orbital_index, &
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
                if (cursor%indexed) call replay_index%remember(da,one_electron_partner_orbital_index,direct_coefficient_count)

            end do
        end do

        ! Accumulate direct and exchange terms in multipole, symmetry-block, and label order.
        do mcp_channel = 32, 32 + angular_input%file%header%max_multipole_rank
            multipole_rank = mcp_channel - 32
            if (cursor%indexed) then
                call cursor%start_channel(multipole_rank,diagonal_y,diagonal_x)
            end if
            do coefficient_symmetry_block_index = 1, symmetry_block_count
                call cursor%begin_groups(coefficient_symmetry_block_index,mcp_channel)
                do while (cursor%selected_group(.false.))
                    contracted_coefficient = cursor%normalized_sum()

                    select case (cursor%matches)
                    case (1)
                        call add_exchange(findloc(cursor%orbitals,cursor%orbital,dim=1))

                    case (2)

                        ! Two matching indices: either direct or exchange potential
                        ! contribution

                        first_matching_slot = findloc(cursor%orbitals,cursor%orbital,dim=1)
                        second_matching_slot = findloc(cursor%orbitals,cursor%orbital,dim=1,back=.true.)

                        if (second_matching_slot - first_matching_slot == 2) then
                            !    Direct contribution
                            !
                            partner_integral_slot = first_matching_slot + 3
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            second_potential_orbital_index = cursor%orbitals(partner_integral_slot)
                            partner_integral_slot = first_matching_slot + 1
                            if (partner_integral_slot > 4) partner_integral_slot = partner_integral_slot - 4
                            first_potential_orbital_index = cursor%orbitals(partner_integral_slot)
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
                            if (cursor%orbitals(integral_orbital_slot) == cursor%orbital) cycle
                            selected_integral_orbital_index = cursor%orbitals(integral_orbital_slot)
                            second_potential_orbital_index = selected_integral_orbital_index
                            first_potential_orbital_index = cursor%orbital
                            packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                                & first_potential_orbital_index)*orbital_index_radix + multipole_rank
                            call add_exchange(mod(integral_orbital_slot+1,4)+1)
                        end do

                        call add_direct(.false.)

                    case (4)

                        ! Four matching indices: direct potential contribution

                        second_potential_orbital_index = cursor%orbital
                        first_potential_orbital_index = cursor%orbital
                        packed_potential_label = (second_potential_orbital_index*orbital_index_radix + &
                            & first_potential_orbital_index)*orbital_index_radix + multipole_rank

                        call add_direct(.true.)
                    end select

                end do
            end do
        end do
    contains
        subroutine add_direct(four_matches)
            logical, intent(in) :: four_matches
            integer :: i
            if (coefficient_symmetry_block_index>1) then
                i=cursor%matching_index(ya,packed_potential_label,y_potential_coefficient_labels,y_potential_coefficient_count)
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
            if (cursor%indexed) call replay_index%remember(ya,packed_potential_label,i)
        end subroutine

        subroutine add_exchange(slot)
            integer, intent(in) :: slot
            integer :: source, first, second, label, index

            source = cursor%orbitals(mod(slot+1,4)+1)
            first = cursor%orbitals(mod(slot,4)+1)
            second = cursor%orbitals(mod(slot+2,4)+1)
            ! With two matches on opposite pairs, Y contains the target and
            ! the other partner. Put the target first as in diagonal exchange.
            if (cursor%matches == 2 .and. first /= cursor%orbital) then
                second = first
                first = cursor%orbital
            end if
            label = ((source*orbital_index_radix + second)*orbital_index_radix + first)*orbital_index_radix + multipole_rank

            if (coefficient_symmetry_block_index > 1 .or. cursor%matches == 2) then
                index=cursor%matching_index(xa,label,exchange_coefficient_labels,exchange_coefficient_count)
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
            if (cursor%indexed) call replay_index%remember(xa,label,exchange_coefficient_count)
        end subroutine add_exchange
    end subroutine add_groups
end module orbital_potential_terms
