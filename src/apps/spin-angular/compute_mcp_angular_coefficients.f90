! Generate and sort the angular contributions to one spin-angular symmetry block.
module mcp_angular_coefficients
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: compute_spin_angular_coefficients
contains

    ! For each retained CSF pair, generate scalar T(ab) and Coulomb V^k(abcd) contributions.
    ! The orbital indices a, b, c and d label the radial integral of multipole rank k.
    subroutine compute_spin_angular_coefficients (symmetry_block_index, is_restart, mpi_rank, mpi_process_count, &
        & output_file_prefix, temporary_file_prefix, lbl_prefix)
        ! Module dependencies
        use terminal_output, only: report_sorted_coefficients
        use lbl_angular_reuse, only: prefix_record, lbl_prefix_block, read_lbl_column
        use mcp_generation_options, only: mcp_temporary_units, angular_coefficient_cutoff
        use calculation_file_units, only: summary_output_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use csf_progress, only: csf_progress_reporter
        use iso_fortran_env, only: int64
        use rangular_profile, only: stage_clock, record_stage, pair_loop_profile, detailed_stage_timing
        use angular_scratch, only: write_sparse_position
        use rangular_reuse, only: reuse_requested, begin_reuse_block, end_reuse_block, load_reused_pair
        use grasp_parameters,   only:  max_orbitals, orbital_index_radix

        ! Procedure interfaces
        use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary

        ! Module dependencies
        use angular_record_trace, only: angular_record_trace_active, write_angular_record_block, &
            write_angular_record, write_angular_record_from_label
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients

        ! Procedure interfaces
        use write_mcp_sparsity_interface, only: write_mcp_sparsity
        use sort_mcp_coefficients_interface, only: sort_mcp_coefficients
        use sort_mcp_coefficients_in_memory_interface, only: sort_mcp_coefficients_in_memory
        use try_allocate_sort_buffers_interface, only: try_allocate_sort_buffers

        ! Module dependencies
        use angular_coefficient_buffer_state,  only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use debug_output_settings,   only: angular_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use csf_block_cutoffs,    only: active_csf_cutoffs
        use mcp_generation_options,     only: max_coulomb_multipole_rank, diagonal_only, use_first_order_restriction
        use orbital_csf_basis,     only: csf_count, csf_subshell_occupations, orbital_count
        use csf_coupling_data,    only: csf_subshell_quantum_codes, csf_angular_codes
        use angular_coefficient_channels, only: &
            channel_coefficients, channel_csf_columns, channel_matrix_positions, channel_packed_orbital_labels
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients

        ! Procedure interfaces
        use open_temporary_mcp_channels_interface, only: open_temporary_mcp_channels

        ! Module dependencies
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        type(lbl_prefix_block), intent(inout) :: lbl_prefix
        integer  :: symmetry_block_index
        integer  :: mpi_rank
        integer  :: mpi_process_count
        logical, intent(in) :: is_restart
        character(len=*), intent(in) :: output_file_prefix, temporary_file_prefix

        type(prefix_record), allocatable :: retained_column_records(:)
        integer :: retained_record_index

        ! Local constants
        integer, parameter :: orbital_index_radix_squared = orbital_index_radix*orbital_index_radix
        integer, parameter :: initial_sort_buffer_capacity = 8388608

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer :: record_status
        character(512) :: record_message
        integer :: storage_status
        integer, pointer :: two_electron_counts_by_rank(:)
        logical :: channel_spilled_to_disk(31:32+max_coulomb_multipole_rank)
        integer(int64) :: detail_start
        type(pair_loop_profile) :: timing
        integer :: first_bra_csf_column_index,first_ket_csf_row_index,matrix_element_position, &
            & one_electron_coefficient_count,multipole_rank, &
            & bra_csf_column_index,ket_csf_row_index,orbital_a,orbital_b,packed_orbital_label,angular_coefficient_index,orbital_c, &
            orbital_d, orbital_swap_count, orbital_swap_temporary, first_orbital_pair_label, second_orbital_pair_label, &
                & distinct_radial_integral_count
        real(real64) :: one_electron_shell_coefficients(max_orbitals)
        real(real64) :: two_electron_angular_coefficient
        logical :: is_direct_monopole_integral, increment_matrix_position
        integer :: sort_capacity_per_channel
        integer(int64) :: stage_start_count
        ! Divide the initial buffer capacity among T and all V channels.
        stage_start_count = stage_clock()
        sort_capacity_per_channel = initial_sort_buffer_capacity/(2+max_coulomb_multipole_rank)
        allocate(two_electron_counts_by_rank(0:max_coulomb_multipole_rank), stat=storage_status)
        if (storage_status /= 0) error stop "compute_spin_angular_coefficients: cannot allocate two_electron_counts_by_rank"
        allocate(channel_coefficients(sort_capacity_per_channel, max_coulomb_multipole_rank+2), stat=storage_status)
        if (storage_status /= 0) error stop "compute_spin_angular_coefficients: cannot allocate channel_coefficients"
        allocate(channel_csf_columns(sort_capacity_per_channel, max_coulomb_multipole_rank+2), stat=storage_status)
        if (storage_status /= 0) error stop "compute_spin_angular_coefficients: cannot allocate channel_csf_columns"
        allocate(channel_matrix_positions(sort_capacity_per_channel, max_coulomb_multipole_rank+2), stat=storage_status)
        if (storage_status /= 0) error stop "compute_spin_angular_coefficients: cannot allocate channel_matrix_positions"
        allocate(channel_packed_orbital_labels(sort_capacity_per_channel, max_coulomb_multipole_rank+2), stat=storage_status)
        if (storage_status /= 0) error stop "compute_spin_angular_coefficients: cannot allocate channel_packed_orbital_labels"
        channel_spilled_to_disk = .false.
        !
        ! The application entry point starts a fresh generation for each block.
        if (is_restart) then
            write (error_unit, *)  "Not ready for RESTART"
            error stop 1
        else
            first_bra_csf_column_index = 1 + mpi_rank
            matrix_element_position = 0
            one_electron_coefficient_count = 0
            do multipole_rank = 0, max_coulomb_multipole_rank
                two_electron_counts_by_rank(multipole_rank) = 0
            end do
        end if
        call manage_angular_coefficient_buffer (1)
        if (reuse_requested) call begin_reuse_block()
        if (angular_record_trace_active) call write_angular_record_block(symmetry_block_index, csf_count, &
            & mpi_rank, mpi_process_count, orbital_count, orbital_index_radix, 0_int64, 0_int64)
        call record_stage("coefficient_buffer_allocation", symmetry_block_index, stage_start_count)
        stage_start_count = stage_clock()
        if (angular_debug_flags(2) .or. angular_debug_flags(3)) then
            call ensure_debug_output()
            write (angular_debug_unit,'(/"From compute_spin_angular_coefficients:")')
        end if
        ! Visit the bra columns in block order.
        do bra_csf_column_index = first_bra_csf_column_index, csf_count, mpi_process_count
            ! Replay verified LBL columns with fresh sparse positions for this output.
            if (allocated(lbl_prefix%offsets)) then
                if (read_lbl_column(lbl_prefix, bra_csf_column_index, retained_column_records)) then
                    do retained_record_index = 1, size(retained_column_records)
                        if (retained_column_records(retained_record_index)%channel == 30) then
                            if (matrix_element_position >= huge(0)-1) error stop "LBL sparse position exceeds integer capacity"
                            matrix_element_position = matrix_element_position + 1
                            call write_sparse_position(symmetry_block_index, bra_csf_column_index, &
                                retained_column_records(retained_record_index)%row, &
                                matrix_element_position, timing%staging)
                        else
                            if (angular_record_trace_active) call write_angular_record_from_label( &
                                & symmetry_block_index, bra_csf_column_index, retained_column_records(retained_record_index)%row, &
                                & retained_column_records(retained_record_index)%channel, &
                                & int(retained_column_records(retained_record_index)%label, int64), &
                                & retained_column_records(retained_record_index)%coefficient)
                            call store_contribution(retained_column_records(retained_record_index)%channel, &
                                & retained_column_records(retained_record_index)%label, &
                                & retained_column_records(retained_record_index)%coefficient)
                        end if
                    end do
                    cycle
                end if
            end if
            first_ket_csf_row_index = 1
            ! Visit the stored half of the matrix. Beyond the cutoff, keep only the diagonal.
            do ket_csf_row_index = first_ket_csf_row_index, bra_csf_column_index
                if (diagonal_only .or. (use_first_order_restriction .and. (ket_csf_row_index > &
                    active_csf_cutoffs(symmetry_block_index))) ) then
                    if (ket_csf_row_index/=bra_csf_column_index) cycle
                end if
                if (lbl_prefix%report_visits) lbl_prefix%generated_pairs = lbl_prefix%generated_pairs + 1
                ! Reserve a position immediately for the diagonal. An off-diagonal pair
                ! receives one position when its first retained contribution is emitted.
                if (ket_csf_row_index /= bra_csf_column_index) then
                    increment_matrix_position = .true.
                else
                    matrix_element_position = matrix_element_position + 1
                    increment_matrix_position = .false.
                end if
                if (reuse_requested) then
                    if (detailed_stage_timing) detail_start = stage_clock()
                    call load_reused_pair(bra_csf_column_index,ket_csf_row_index,orbital_a,orbital_b, &
                        & one_electron_shell_coefficients(1))
                    if (detailed_stage_timing) call timing%reuse_cache%add(detail_start)
                end if
                if (ket_csf_row_index /= bra_csf_column_index) then
                    if (.not. reuse_requested) then
                        if (detailed_stage_timing) detail_start = stage_clock()
                        call calculate_one_electron_scalar_coefficients(bra_csf_column_index, &
                            & ket_csf_row_index,orbital_a,orbital_b,one_electron_shell_coefficients)
                        if (detailed_stage_timing) call timing%one_electron%add(detail_start)
                    end if
                    ! A rejected pair defines only orbital_a. Do not inspect the other outputs.
                    if (orbital_a /= 0) then
                        if (orbital_a /= orbital_b .and. &
                            abs(one_electron_shell_coefficients(1)) > angular_coefficient_cutoff) then
                            matrix_element_position = matrix_element_position + 1
                            increment_matrix_position = .false.
                            packed_orbital_label = min(orbital_a,orbital_b) * orbital_index_radix + max(orbital_a,orbital_b)
                            if (angular_record_trace_active) call write_angular_record(symmetry_block_index, &
                                bra_csf_column_index, ket_csf_row_index, 31, orbital_a, orbital_b, 0, 0, 0, &
                                one_electron_shell_coefficients(1))
                            call store_contribution(31, packed_orbital_label, one_electron_shell_coefficients(1))
                        end if
                    end if
                end if
                ! The Coulomb kernel groups the orbital indices into density pairs (a,c) and (b,d).
                if (.not. reuse_requested) then
                    angular_coefficient_count = 0
                    if (detailed_stage_timing) detail_start = stage_clock()
                    call calculate_two_electron_angular_coefficients (bra_csf_column_index, ket_csf_row_index, &
                        & calculate_closed_shell_mcp, 0, 1)
                    if (detailed_stage_timing) call timing%two_electron%add(detail_start)
                end if
                do angular_coefficient_index = 1, angular_coefficient_count
                    two_electron_angular_coefficient = angular_coefficients(angular_coefficient_index)
                    if (abs (two_electron_angular_coefficient) > angular_coefficient_cutoff) then
                        orbital_a = angular_coefficient_labels(1,angular_coefficient_index)
                        orbital_b = angular_coefficient_labels(2,angular_coefficient_index)
                        orbital_c = angular_coefficient_labels(3,angular_coefficient_index)
                        orbital_d = angular_coefficient_labels(4,angular_coefficient_index)
                        multipole_rank  = angular_coefficient_labels(5,angular_coefficient_index)
                        ! MCDHF assembles direct monopole terms separately from the MCP groups.
                        is_direct_monopole_integral=(multipole_rank==0).and.(orbital_a==orbital_c).and.(orbital_b==orbital_d)
                        if (.not. is_direct_monopole_integral) then
                            if (angular_record_trace_active) call write_angular_record(symmetry_block_index, &
                                bra_csf_column_index, ket_csf_row_index, 32+multipole_rank, orbital_a, orbital_b, &
                                orbital_c, orbital_d, multipole_rank, &
                                two_electron_angular_coefficient)
                            ! Order each density pair and pack the two pair labels in ascending order.
                            orbital_swap_count = 0
                            if (orbital_a > orbital_c) then
                                orbital_swap_temporary = orbital_c
                                orbital_c = orbital_a
                                orbital_a = orbital_swap_temporary
                                orbital_swap_count = orbital_swap_count + 1
                            end if
                            if (orbital_b > orbital_d) then
                                orbital_swap_temporary = orbital_d
                                orbital_d = orbital_b
                                orbital_b = orbital_swap_temporary
                                orbital_swap_count = orbital_swap_count + 1
                            end if
                            if (increment_matrix_position) then
                                matrix_element_position = matrix_element_position + 1
                                increment_matrix_position = .false.
                            end if
                            first_orbital_pair_label = orbital_a * orbital_index_radix + orbital_c
                            second_orbital_pair_label = orbital_b * orbital_index_radix + orbital_d
                            if (first_orbital_pair_label < second_orbital_pair_label) then
                                packed_orbital_label = first_orbital_pair_label * orbital_index_radix_squared + &
                                & second_orbital_pair_label
                            else
                                packed_orbital_label = second_orbital_pair_label * orbital_index_radix_squared + &
                                & first_orbital_pair_label
                            end if
                            call store_contribution(32+multipole_rank, packed_orbital_label, two_electron_angular_coefficient)

                        end if
                    end if
                end do
                ! Scratch channel 30 records the column, row and cumulative sparse position.
                if ((ket_csf_row_index == bra_csf_column_index) .or. (.not. increment_matrix_position)) then
                    call write_sparse_position(symmetry_block_index, bra_csf_column_index, &
                        ket_csf_row_index, &
                        matrix_element_position, timing%staging)
                end if
            end do
            call progress%report("Angular coefficients", symmetry_block_index, bra_csf_column_index, csf_count)
        end do
        call record_stage("pair_generation_and_buffering", symmetry_block_index, stage_start_count, &
            int(one_electron_coefficient_count,int64) + sum(int(two_electron_counts_by_rank,int64)), &
            & storage="memory_or_spill")
        call timing%report(symmetry_block_index, include_cache=.true.)
        if (reuse_requested) call end_reuse_block(symmetry_block_index)
        stage_start_count = stage_clock()
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)
        call manage_angular_coefficient_buffer (3)
        call record_stage("csf_and_pair_buffer_release", symmetry_block_index, stage_start_count)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) one_electron_coefficient_count, " T coefficients generated;"
            do multipole_rank = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) two_electron_counts_by_rank(multipole_rank)," V(k=",multipole_rank, &
                    ") coefficients generated;"
            end do
        end if
        ! Convert scratch channel 30 to the column ends and row indices in the .30 file.
        stage_start_count = stage_clock()
        rewind(mcp_temporary_units(30), iostat=record_status, iomsg=record_message)
        if (record_status /= 0) &
            call fail_file_io("rewind temporary MCP channel", record_status, record_message, symmetry_block_index)
        call write_mcp_sparsity (write_mcp_sparsity_summary, matrix_element_position, angular_debug_flags(4), &
            symmetry_block_index, mpi_rank, &
            & mpi_process_count, output_file_prefix)
        close(mcp_temporary_units(30), status = "DELETE", iostat=record_status, iomsg=record_message)
        if (record_status /= 0) &
            call fail_file_io("close temporary MCP channel", record_status, record_message, symmetry_block_index)
        call record_stage("sparse_structure_and_output", symmetry_block_index, stage_start_count, &
            & int(matrix_element_position,int64), storage="disk")
        ! Sort T contributions by packed radial-integral label.
        stage_start_count = stage_clock()
        if (.not. channel_spilled_to_disk(31)) then
            call sort_mcp_coefficients_in_memory(31,sort_capacity_per_channel,(one_electron_coefficient_count), &
                & distinct_radial_integral_count, angular_debug_flags(2), &
                & symmetry_block_index, output_file_prefix)
            call record_stage("sort_and_output", symmetry_block_index, stage_start_count, &
                & int(one_electron_coefficient_count,int64), 31, "memory")
        else
            rewind(mcp_temporary_units(31), iostat=record_status, iomsg=record_message)
            if (record_status /= 0) &
                call fail_file_io("rewind temporary MCP channel", record_status, record_message, symmetry_block_index)
            call sort_mcp_coefficients (31, (one_electron_coefficient_count), distinct_radial_integral_count, &
                angular_debug_flags(2), &
                & symmetry_block_index, &
                & output_file_prefix)
            close(mcp_temporary_units(31), status = "DELETE", iostat=record_status, iomsg=record_message)
            if (record_status /= 0) &
                call fail_file_io("close temporary MCP channel", record_status, record_message, symmetry_block_index)
            call record_stage("sort_and_output", symmetry_block_index, stage_start_count, &
                & int(one_electron_coefficient_count,int64), 31, "disk")
        end if
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0)                   &
            write (summary_output_unit,*) distinct_radial_integral_count, " I(ab) integrals;"
        ! Sort each V multipole channel separately.
        do multipole_rank = 0, max_coulomb_multipole_rank
            stage_start_count = stage_clock()
            if (.not. channel_spilled_to_disk(32+multipole_rank)) then
                call sort_mcp_coefficients_in_memory(multipole_rank+32,sort_capacity_per_channel, &
                    & (two_electron_counts_by_rank(multipole_rank)),distinct_radial_integral_count, &
                    & angular_debug_flags(3),symmetry_block_index,output_file_prefix)
                call record_stage("sort_and_output", symmetry_block_index, stage_start_count, &
                    & int(two_electron_counts_by_rank(multipole_rank),int64), multipole_rank+32, "memory")
            else
                rewind(mcp_temporary_units(multipole_rank+32), iostat=record_status, iomsg=record_message)
                if (record_status /= 0) &
                    call fail_file_io("rewind temporary MCP channel", record_status, record_message, symmetry_block_index)
                call sort_mcp_coefficients (multipole_rank+32, (two_electron_counts_by_rank(multipole_rank)), &
                    & distinct_radial_integral_count, angular_debug_flags(3), &
                    & symmetry_block_index, output_file_prefix)
                close(mcp_temporary_units(multipole_rank+32), status = "DELETE", iostat=record_status, iomsg=record_message)
                if (record_status /= 0) &
                    call fail_file_io("close temporary MCP channel", record_status, record_message, symmetry_block_index)
                call record_stage("sort_and_output", symmetry_block_index, stage_start_count, &
                    & int(two_electron_counts_by_rank(multipole_rank),int64), multipole_rank+32, "disk")
            end if
            if (nondefault_options_flag /= 0 .and. mpi_rank == 0)               &
                write (summary_output_unit,*) "multipole_rank = ", multipole_rank, &
                    ", distinct Slater integrals = ", distinct_radial_integral_count
        end do
        call report_sorted_coefficients(symmetry_block_index, int(one_electron_coefficient_count,int64), &
            sum(int(two_electron_counts_by_rank,int64)))
        if (allocated(channel_coefficients)) then
            deallocate(channel_coefficients)
        else
            write(error_unit,'(a)') "compute_spin_angular_coefficients: channel_coefficients is not allocated"
        end if
        if (allocated(channel_csf_columns)) then
            deallocate(channel_csf_columns)
        else
            write(error_unit,'(a)') "compute_spin_angular_coefficients: channel_csf_columns is not allocated"
        end if
        if (allocated(channel_matrix_positions)) then
            deallocate(channel_matrix_positions)
        else
            write(error_unit,'(a)') "compute_spin_angular_coefficients: channel_matrix_positions is not allocated"
        end if
        if (allocated(channel_packed_orbital_labels)) then
            deallocate(channel_packed_orbital_labels)
        else
            write(error_unit,'(a)') "compute_spin_angular_coefficients: channel_packed_orbital_labels is not allocated"
        end if
        if (associated(two_electron_counts_by_rank)) then
            deallocate(two_electron_counts_by_rank)
        else
            write(error_unit,'(a)') "compute_spin_angular_coefficients: two_electron_counts_by_rank is not allocated"
        end if
    contains
        ! Both retained and newly generated contributions follow the existing memory/spill policy.
        subroutine store_contribution(mcp_channel_index, packed_integral_label, angular_coefficient)
            integer, intent(in) :: mcp_channel_index, packed_integral_label
            real(real64), intent(in) :: angular_coefficient
            integer :: channel_array_index, channel_coefficient_count, buffered_coefficient_index, &
                & coefficient_channel_count, new_capacity
            integer(int64) :: requested_total_capacity
            integer :: buffered_counts(2+max_coulomb_multipole_rank)
            logical :: grew
            if (detailed_stage_timing) detail_start = stage_clock()
            if (mcp_channel_index == 31) then
                if (one_electron_coefficient_count >= huge(0)-1) error stop "Scalar count exceeds integer capacity"
                one_electron_coefficient_count = one_electron_coefficient_count + 1
                channel_coefficient_count = one_electron_coefficient_count
            else
                if (two_electron_counts_by_rank(mcp_channel_index-32) >= huge(0)- &
                    & 1) error stop "Coulomb count exceeds integer capacity"
                two_electron_counts_by_rank(mcp_channel_index-32) = two_electron_counts_by_rank(mcp_channel_index-32) + 1
                channel_coefficient_count = two_electron_counts_by_rank(mcp_channel_index-32)
            end if
            channel_array_index = mcp_channel_index-30
            coefficient_channel_count = 2+max_coulomb_multipole_rank
            if (.not. channel_spilled_to_disk(mcp_channel_index) .and. channel_coefficient_count > sort_capacity_per_channel) then
                requested_total_capacity = (int(sort_capacity_per_channel,int64)+ &
                    & max(1, sort_capacity_per_channel/2))*coefficient_channel_count
                grew = .false.
                if (requested_total_capacity <= huge(0)/3_int64) then
                    new_capacity = int(requested_total_capacity)/coefficient_channel_count
                    buffered_counts = [one_electron_coefficient_count, two_electron_counts_by_rank]
                    buffered_counts(channel_array_index) = channel_coefficient_count-1
                    where (channel_spilled_to_disk) buffered_counts = 0
                    call try_allocate_sort_buffers(new_capacity, buffered_counts, grew)
                end if
                if (grew) then
                    sort_capacity_per_channel = new_capacity
                else
                    call open_temporary_mcp_channels(symmetry_block_index, mcp_channel_index, temporary_file_prefix)
                    do buffered_coefficient_index = 1, channel_coefficient_count-1
                        write(mcp_temporary_units(mcp_channel_index), iostat=record_status, &
                            iomsg=record_message) channel_csf_columns(buffered_coefficient_index, &
                            & channel_array_index), &
                            channel_matrix_positions(buffered_coefficient_index,channel_array_index), &
                                & channel_packed_orbital_labels(buffered_coefficient_index,channel_array_index), &
                            channel_coefficients(buffered_coefficient_index,channel_array_index)
                        if (record_status /= 0) &
                            call fail_file_io("Writing temporary MCP channel", record_status, record_message, symmetry_block_index)
                    end do
                    channel_spilled_to_disk(mcp_channel_index) = .true.
                end if
            end if
            if (channel_spilled_to_disk(mcp_channel_index)) then
                write(mcp_temporary_units(mcp_channel_index), iostat=record_status, iomsg=record_message) bra_csf_column_index, &
                    matrix_element_position, &
                    & packed_integral_label, angular_coefficient
                if (record_status /= 0) &
                    call fail_file_io("Writing temporary MCP channel", record_status, record_message, symmetry_block_index)
            else
                channel_csf_columns(channel_coefficient_count,channel_array_index) = bra_csf_column_index
                channel_matrix_positions(channel_coefficient_count,channel_array_index) = matrix_element_position
                channel_packed_orbital_labels(channel_coefficient_count,channel_array_index) = packed_integral_label
                channel_coefficients(channel_coefficient_count,channel_array_index) = angular_coefficient
            end if
            if (detailed_stage_timing) call timing%staging%add(detail_start)
        end subroutine
    end subroutine compute_spin_angular_coefficients
end module mcp_angular_coefficients
