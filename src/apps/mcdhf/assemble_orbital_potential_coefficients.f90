! Contract MCP contributions with the current mixing coefficients to form orbital-equation
! coefficients.
module orbital_potential_coefficients
    implicit none (type, external)

    ! Module interface
    private
    public :: assemble_orbital_potential_coefficients
contains

    ! Form direct, exchange, and off-diagonal one-electron coefficients for the current orbital.
    subroutine assemble_orbital_potential_coefficients(extended_optimal_level, orbital_index)
        ! Module dependencies
        use mcp_file_metadata, only: mcp_input_units
        use, intrinsic :: iso_fortran_env, only: real64, int64, error_unit
        use grasp_parameters,    only: orbital_index_radix
        use input_error_handling, only: fail_input_io
        use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa, orbital_two_j
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, matrix_partner_indices
        use mcp_file_metadata, only: max_mcp_file_multipole_rank
        use serial_mpi_context, only: mpi_process_count, mpi_rank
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
        use solver_profile, only: solver_now, record_solver_stage, solver_profile_enabled
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        logical  :: extended_optimal_level

        ! Local constants
        character(len=*), parameter :: routine_name = "assemble_orbital_potential_coefficients"
        real(real64), parameter :: eps = 1.0e-10_real64

        ! Local declarations
        integer :: storage_status
        integer :: one_electron_partner_orbital_index
        integer  :: decoded_integral_orbital_indices(4)
        integer :: coefficient_buffer_size, current_orbital_kappa, current_orbital_two_j, packed_orbital_label_offset, &
            & packed_orbital_label_stride, partner_orbital_index, multipole_rank, symmetry_block_index, csf_index, &
            & partner_orbital_two_j, maximum_multipole_rank, &
            minimum_multipole_rank, mcp_channel, coefficient_index, coefficient_symmetry_block_index, &
                & stored_symmetry_block_index, stored_channel_coefficient_count, io_status, &
                & packed_integral_label, contribution_count, &
            first_scalar_orbital_index, csf_column_index, packed_potential_label, current_orbital_occurrence_count, &
                & integral_orbital_slot, partner_integral_slot, exchange_source_orbital_index, &
                & first_potential_orbital_index, second_potential_orbital_index, matched_orbital_count, &
                & first_matching_slot, second_matching_slot, &
            packed_exchange_label, selected_integral_orbital_index
        real(real64) :: current_orbital_weight, diagonal_density_sum, direct_potential_coefficient, &
            & exchange_potential_coefficient, contracted_coefficient,  weighted_coefficient_contribution
        real(real64) :: stage_started, payload_seconds, contraction_seconds, decode_seconds, skip_seconds
        integer(int64) :: payload_records, payload_bytes, contraction_records, decode_records, skipped_groups, skipped_bytes
        character :: mcp_record_signature*3
        real(real64), pointer :: channel_coefficients(:)
        integer, pointer :: channel_csf_columns(:), channel_matrix_positions(:)

        ! Initializations

        coefficient_buffer_size = 1
        allocate(channel_coefficients(coefficient_buffer_size), stat=storage_status)
        if (storage_status /= 0) error stop "assemble_orbital_potential_coefficients: cannot allocate channel_coefficients"
        allocate(channel_csf_columns(coefficient_buffer_size), stat=storage_status)
        if (storage_status /= 0) error stop "assemble_orbital_potential_coefficients: cannot allocate channel_csf_columns"
        allocate(channel_matrix_positions(coefficient_buffer_size), stat=storage_status)
        if (storage_status /= 0) error stop "assemble_orbital_potential_coefficients: cannot allocate channel_matrix_positions"

        direct_coefficient_count = 0
        exchange_coefficient_count = 0
        y_potential_coefficient_count = 0

        current_orbital_kappa = orbital_kappa(orbital_index)
        current_orbital_two_j = orbital_two_j(orbital_index)
        current_orbital_weight = orbital_occupation_weights(orbital_index)

        ! Accumulate direct potential coefficients from the diagonal density.

        stage_started = solver_now()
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

        if (solver_profile_enabled()) call record_solver_stage("density_evaluation", 0, orbital_index, 0, &
            solver_now()-stage_started, source="potential")
        payload_seconds = 0.0_real64
        contraction_seconds = 0.0_real64
        decode_seconds = 0.0_real64
        skip_seconds = 0.0_real64
        payload_records = 0_int64
        payload_bytes = 0_int64
        contraction_records = 0_int64
        decode_records = 0_int64
        skipped_groups = 0_int64
        skipped_bytes = 0_int64

        ! Rewind the MCP channels for the orbital-equation contractions.

        do mcp_channel = 30, 32 + max_mcp_file_multipole_rank
            rewind (mcp_input_units(mcp_channel), iostat=io_status)
            if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                "spin-angular orbital potential rewind")
            if (mcp_channel /= 30) then
                do coefficient_index = 1, 3
                    read (mcp_input_units(mcp_channel), iostat=io_status)
                    if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                        "spin-angular orbital potential skip header or payload")
                    cycle
                end do
            else
                do coefficient_index = 1, 3
                    read (mcp_input_units(mcp_channel), iostat=io_status)
                    if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                        "spin-angular orbital potential skip header or payload")
                    read (mcp_input_units(mcp_channel), iostat=io_status)
                    if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                        "spin-angular orbital potential skip header or payload")
                end do
            end if
        end do

        ! Read the MCP one-electron groups for off-diagonal orbital couplings.

        do coefficient_symmetry_block_index = 1, symmetry_block_count

            call read_potential_structure(coefficient_symmetry_block_index)

            ! Read the corresponding one-electron block header from MCP channel 31.
            read (mcp_input_units(31), iostat=io_status) mcp_record_signature, stored_symmetry_block_index, csf_count, &
                & stored_channel_coefficient_count
            if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(31), &
                "spin-angular orbital potential block or channel header")
            if (stored_symmetry_block_index /= coefficient_symmetry_block_index) then
                write (error_unit, *) routine_name, " branch 2: block index mismatch"
                call fail_input_io(0, mcp_input_units(31), "spin-angular orbital potential inconsistent block header")
            end if

            ! Loop over labels having non-zero coefficients
            ! it exits when no more labels for the block

            do
                read (mcp_input_units(31), iostat=io_status) packed_integral_label, contribution_count
                if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(31), &
                    "spin-angular orbital potential label/count")

                ! 0, 0 marks the end of a block. This is the normal exit

                if (packed_integral_label==0 .and. contribution_count==0) then
                    deallocate(matrix_partner_indices)
                    exit                              ! Actually to next block
                end if

                ! Decode the labels of I(ab) ***
                if (solver_profile_enabled()) stage_started = solver_now()
                first_scalar_orbital_index = mod(packed_integral_label,orbital_index_radix)
                partner_orbital_index = packed_integral_label/orbital_index_radix
                if (solver_profile_enabled()) then
                    decode_seconds = decode_seconds + solver_now() - stage_started
                    decode_records = decode_records + 1_int64
                end if

                ! Skip one-electron integrals that do not contain the current orbital.

                if (first_scalar_orbital_index/=orbital_index .and. partner_orbital_index/=orbital_index) then
                    if (solver_profile_enabled()) stage_started = solver_now()
                    read (mcp_input_units(31), iostat=io_status)                         ! No contributions from this integral; skip
                    if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(31), &
                        "spin-angular orbital potential skip header or payload")
                    if (solver_profile_enabled()) then
                        skip_seconds = skip_seconds + solver_now() - stage_started
                        skipped_groups = skipped_groups + 1_int64
                        skipped_bytes = skipped_bytes + 16_int64*int(contribution_count,int64)
                    end if
                    cycle                             ! to next label
                end if

                if (contribution_count > coefficient_buffer_size) then
                    if (associated(channel_coefficients)) then
                        deallocate(channel_coefficients)
                    else
                        write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_coefficients is not allocated"
                    end if
                    if (associated(channel_csf_columns)) then
                        deallocate(channel_csf_columns)
                    else
                        write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_csf_columns is not allocated"
                    end if
                    if (associated(channel_matrix_positions)) then
                        deallocate(channel_matrix_positions)
                    else
                        write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_matrix_positions is not allocated"
                    end if
                    coefficient_buffer_size = contribution_count
                    allocate(channel_coefficients(coefficient_buffer_size), stat=storage_status)
                    if (storage_status /= 0) &
                        error stop "assemble_orbital_potential_coefficients: cannot allocate channel_coefficients"
                    allocate(channel_csf_columns(coefficient_buffer_size), stat=storage_status)
                    if (storage_status /= 0) &
                        error stop "assemble_orbital_potential_coefficients: cannot allocate channel_csf_columns"
                    allocate(channel_matrix_positions(coefficient_buffer_size), stat=storage_status)
                    if (storage_status /= 0) &
                        error stop "assemble_orbital_potential_coefficients: cannot allocate channel_matrix_positions"
                end if

                ! Read the column index, the sparse matrix index, and the

                if (solver_profile_enabled()) stage_started = solver_now()
                read (mcp_input_units(31), iostat=io_status) (channel_csf_columns(coefficient_index), &
                    & channel_matrix_positions(coefficient_index), &
                    & channel_coefficients(coefficient_index),coefficient_index=1,contribution_count)
                if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(31), &
                    "spin-angular orbital potential coefficient payload")
                if (solver_profile_enabled()) then
                    payload_seconds = payload_seconds + solver_now() - stage_started
                    payload_records = payload_records + int(contribution_count,int64)
                    payload_bytes = payload_bytes + 16_int64*int(contribution_count,int64)
                end if

                ! Add up all the contributions from this integral;
                ! off-diagonal contributions have double the weight

                if (solver_profile_enabled()) stage_started = solver_now()
                contracted_coefficient = 0.0_real64
                do coefficient_index = 1, contribution_count
                    csf_index = matrix_partner_indices(channel_matrix_positions(coefficient_index))
                    csf_column_index = channel_csf_columns(coefficient_index)

                    weighted_coefficient_contribution = csf_density_matrix_element(extended_optimal_level,csf_index, &
                        & csf_column_index,coefficient_symmetry_block_index)*channel_coefficients(coefficient_index)

                    if (csf_index /= csf_column_index) weighted_coefficient_contribution = &
                        & weighted_coefficient_contribution + weighted_coefficient_contribution
                    contracted_coefficient = contracted_coefficient + weighted_coefficient_contribution
                end do
                if (solver_profile_enabled()) then
                    contraction_seconds = contraction_seconds + solver_now() - stage_started
                    contraction_records = contraction_records + int(contribution_count,int64)
                end if
                contracted_coefficient = 0.5_real64*contracted_coefficient/current_orbital_weight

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

            end do                             ! For labels
        end do                                     ! For blocks

        ! Read the MCP two-electron groups for direct and exchange potentials.

        do mcp_channel = 32, 32 + max_mcp_file_multipole_rank

            ! ...Re-position file mcp.30

            rewind (mcp_input_units(30), iostat=io_status)
            if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(30), &
                "spin-angular orbital potential rewind")
            do coefficient_index = 1, 6
                read (mcp_input_units(30), iostat=io_status)
                if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(30), &
                    "spin-angular orbital potential skip header or payload")
            end do

            ! Loop over blocks again, this time, for V-coefficients

            do coefficient_symmetry_block_index = 1, symmetry_block_count
                call read_potential_structure(coefficient_symmetry_block_index)

                read (mcp_input_units(mcp_channel), iostat=io_status) mcp_record_signature, &
                    & stored_symmetry_block_index, csf_count, stored_channel_coefficient_count
                if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                    "spin-angular orbital potential block or channel header")
                if (stored_symmetry_block_index /= coefficient_symmetry_block_index) then
                    write (error_unit, *) routine_name, " branch 4: block index mismatch"
                    call fail_input_io(0, mcp_input_units(mcp_channel), &
                        "spin-angular orbital potential inconsistent block header")
                end if

                multipole_rank = mcp_channel - 32                       ! multipolarity of the integral

                ! Attempt to read another block of data
                do
                    read (mcp_input_units(mcp_channel), iostat=io_status) packed_integral_label, contribution_count
                    if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                        "spin-angular orbital potential label/count")
                    if (packed_integral_label==0 .and. contribution_count==0) then
                        deallocate(matrix_partner_indices)
                        exit
                    end if
                    ! Unpack the orbital indices of R^k(abcd).
                    if (solver_profile_enabled()) stage_started = solver_now()
                    decoded_integral_orbital_indices(4) = mod(packed_integral_label,orbital_index_radix)
                    packed_integral_label = packed_integral_label/orbital_index_radix
                    decoded_integral_orbital_indices(2) = mod(packed_integral_label,orbital_index_radix)
                    packed_integral_label = packed_integral_label/orbital_index_radix
                    decoded_integral_orbital_indices(3) = mod(packed_integral_label,orbital_index_radix)
                    decoded_integral_orbital_indices(1) = packed_integral_label/orbital_index_radix

                    ! Determine the number of indices that match
                    current_orbital_occurrence_count = 0
                    current_orbital_occurrence_count = current_orbital_occurrence_count + &
                        & count(decoded_integral_orbital_indices==orbital_index)
                    if (solver_profile_enabled()) then
                        decode_seconds = decode_seconds + solver_now() - stage_started
                        decode_records = decode_records + 1_int64
                    end if

                    if (current_orbital_occurrence_count == 0) then
                        if (solver_profile_enabled()) stage_started = solver_now()
                        read (mcp_input_units(mcp_channel), iostat=io_status)
                        if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                            & "spin-angular orbital potential skip header or payload")
                        if (solver_profile_enabled()) then
                            skip_seconds = skip_seconds + solver_now() - stage_started
                            skipped_groups = skipped_groups + 1_int64
                            skipped_bytes = skipped_bytes + 16_int64*int(contribution_count,int64)
                        end if
                        cycle
                    end if

                    ! At least one subshell index matches; allocate storage
                    ! for reading in the rest of this block
                    if (contribution_count > coefficient_buffer_size) then
                        if (associated(channel_coefficients)) then
                            deallocate(channel_coefficients)
                        else
                            write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_coefficients is not allocated"
                        end if
                        if (associated(channel_csf_columns)) then
                            deallocate(channel_csf_columns)
                        else
                            write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_csf_columns is not allocated"
                        end if
                        if (associated(channel_matrix_positions)) then
                            deallocate(channel_matrix_positions)
                        else
                            write(error_unit,'(a)') &
                                "assemble_orbital_potential_coefficients: channel_matrix_positions is not allocated"
                        end if
                        coefficient_buffer_size = contribution_count
                        allocate(channel_coefficients(coefficient_buffer_size), stat=storage_status)
                        if (storage_status /= 0) &
                            error stop "assemble_orbital_potential_coefficients: cannot allocate channel_coefficients"
                        allocate(channel_csf_columns(coefficient_buffer_size), stat=storage_status)
                        if (storage_status /= 0) &
                            error stop "assemble_orbital_potential_coefficients: cannot allocate channel_csf_columns"
                        allocate(channel_matrix_positions(coefficient_buffer_size), stat=storage_status)
                        if (storage_status /= 0) &
                            error stop "assemble_orbital_potential_coefficients: cannot allocate channel_matrix_positions"
                    end if

                    ! Read the column, sparse matrix index, and coefficient for each contribution to this integral.
                    if (solver_profile_enabled()) stage_started = solver_now()
                    read (mcp_input_units(mcp_channel), iostat=io_status) (channel_csf_columns(coefficient_index), &
                        & channel_matrix_positions(coefficient_index), &
                        & channel_coefficients(coefficient_index),coefficient_index=1,contribution_count)
                    if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(mcp_channel), &
                        "spin-angular orbital potential coefficient payload")
                    if (solver_profile_enabled()) then
                        payload_seconds = payload_seconds + solver_now() - stage_started
                        payload_records = payload_records + int(contribution_count,int64)
                        payload_bytes = payload_bytes + 16_int64*int(contribution_count,int64)
                    end if

                    ! Add up all the contributions from this integral;
                    ! off-diagonal contributions have double the weight
                    if (solver_profile_enabled()) stage_started = solver_now()
                    contracted_coefficient = 0.0_real64
                    do coefficient_index = 1, contribution_count
                        csf_index = matrix_partner_indices(channel_matrix_positions(coefficient_index))
                        csf_column_index = channel_csf_columns(coefficient_index)
                        weighted_coefficient_contribution = csf_density_matrix_element(extended_optimal_level, &
                            & csf_index,csf_column_index,coefficient_symmetry_block_index)*channel_coefficients(coefficient_index)
                        if (csf_index /= csf_column_index) weighted_coefficient_contribution = &
                            & weighted_coefficient_contribution + weighted_coefficient_contribution
                        contracted_coefficient = contracted_coefficient + weighted_coefficient_contribution
                    end do
                    if (solver_profile_enabled()) then
                        contraction_seconds = contraction_seconds + solver_now() - stage_started
                        contraction_records = contraction_records + int(contribution_count,int64)
                    end if
                    contracted_coefficient = 0.5_real64*contracted_coefficient/current_orbital_weight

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
            end do                                  ! loop for V-Coefficients
        end do

        if (solver_profile_enabled()) then
            call record_solver_stage("potential_decode", 0, orbital_index, 0, decode_seconds, decode_records, &
                0_int64, source="potential")
            call record_solver_stage("potential_payload_read", 0, orbital_index, 0, payload_seconds, payload_records, &
                payload_bytes, source="potential")
            call record_solver_stage("contraction", 0, orbital_index, 0, contraction_seconds, contraction_records, &
                0_int64, source="potential")
            call record_solver_stage("potential_skipped", 0, orbital_index, 0, skip_seconds, skipped_groups, &
                skipped_bytes, source="potential")
        end if

        ! Deallocate storage for arrays local to this routine
        if (associated(channel_coefficients)) then
            deallocate(channel_coefficients)
        else
            write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_coefficients is not allocated"
        end if
        if (associated(channel_csf_columns)) then
            deallocate(channel_csf_columns)
        else
            write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_csf_columns is not allocated"
        end if
        if (associated(channel_matrix_positions)) then
            deallocate(channel_matrix_positions)
        else
            write(error_unit,'(a)') "assemble_orbital_potential_coefficients: channel_matrix_positions is not allocated"
        end if

    contains
        ! Both T and V scans consume one channel-30 structure per block.
        subroutine read_potential_structure(block_index)
            integer, intent(in) :: block_index
            integer :: entry, discarded_column_end, channel_record_count
            real(real64) :: started

            if (solver_profile_enabled()) started = solver_now()
            read (mcp_input_units(30), iostat=io_status) mcp_record_signature, stored_symmetry_block_index, csf_count
            if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(30), &
                "spin-angular orbital potential block or channel header")
            if (stored_symmetry_block_index /= block_index) then
                write (error_unit, *) routine_name, " sparse block index mismatch"
                call fail_input_io(0, mcp_input_units(30), "spin-angular orbital potential inconsistent block header")
            end if
            read (mcp_input_units(30), iostat=io_status) channel_record_count
            if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(30), &
                "spin-angular orbital potential sparse element count")
            stored_matrix_element_count = int(channel_record_count,kind=int64)
            allocate(matrix_partner_indices(stored_matrix_element_count))
            read (mcp_input_units(30), iostat=io_status) (discarded_column_end,entry=mpi_rank + 1, &
                & csf_count,mpi_process_count), &
                (matrix_partner_indices(entry),entry=1, &
                & stored_matrix_element_count)
            if (io_status /= 0) call fail_input_io(io_status, mcp_input_units(30), &
                "spin-angular orbital potential sparse indices")
            if (solver_profile_enabled()) call record_solver_stage("sparse_structure_read", &
                block_index, orbital_index, 30, solver_now()-started, &
                stored_matrix_element_count, 4_int64*(csf_count+stored_matrix_element_count), source="potential")
        end subroutine read_potential_structure
    end subroutine assemble_orbital_potential_coefficients
end module orbital_potential_coefficients
