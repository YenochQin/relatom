! Generate this rank's angular contributions to one spin-angular symmetry block.
module mcp_angular_coefficients_mpi
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: compute_spin_angular_coefficients_mpi
contains

    ! For each retained CSF pair, generate scalar T(ab) and Coulomb V^k(abcd) contributions.
    ! The orbital indices a, b, c and d label the radial integral of multipole rank k.
    subroutine compute_spin_angular_coefficients_mpi (symmetry_block_index, reuse, indexed_output, lbl_prefix)
        ! Module dependencies
        use native_lbl_reuse, only: reuse_source
        use terminal_output, only: report_sorted_coefficients
        use mpi_indexed_mcp, only: indexed_mcp
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_run_logging, only: csf_progress_reporter
        use lbl_angular_reuse, only: prefix_record, lbl_prefix_block, read_lbl_column
        use mcp_generation_options, only: mcp_temporary_units, angular_coefficient_cutoff
        use calculation_file_units, only: summary_output_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: int64, real64, error_unit
        use rangular_profile, only: stage_clock, record_stage, pair_loop_profile, detailed_stage_timing
        use angular_scratch, only: write_sparse_position
        use grasp_parameters,   only:  max_orbitals, orbital_index_radix
        use mpi_state,           only:  mpi_rank, mpi_process_count
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum

        ! Procedure interfaces
        use write_mcp_sparsity_summary_mpi_interface, only: write_mcp_sparsity_summary_mpi

        ! Module dependencies
        use angular_record_trace, only: angular_record_trace_active, write_angular_record_block, &
            write_angular_record, write_angular_record_from_label
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients

        ! Procedure interfaces
        use write_mcp_sparsity_interface, only: write_mcp_sparsity
        use sort_mcp_coefficients_interface, only: sort_mcp_coefficients

        ! Module dependencies
        use angular_coefficient_buffer_state,  only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use debug_output_settings,   only: angular_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use csf_block_cutoffs,    only: active_csf_cutoffs
        use mcp_generation_options,     only: max_coulomb_multipole_rank, diagonal_only, use_first_order_restriction
        use orbital_csf_basis, only: csf_count, orbital_count
        use mpi_shared_csf_descriptors, only: release_shared_csf
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        type(lbl_prefix_block), intent(inout) :: lbl_prefix
        integer  :: symmetry_block_index

        type(reuse_source), intent(in) :: reuse
        type(indexed_mcp), intent(inout) :: indexed_output

        type(prefix_record), allocatable :: retained_column_records(:)
        integer :: retained_record_index

        ! Local constants
        integer, parameter :: orbital_index_radix_squared = orbital_index_radix*orbital_index_radix

        ! Local declarations
        integer :: record_status
        character(512) :: record_message
        integer(int64) :: detail_start
        type(pair_loop_profile) :: timing
        integer :: storage_status
        integer, pointer :: two_electron_counts_by_rank(:)
        integer :: first_bra_csf_column_index,first_ket_csf_row_index, matrix_element_position, one_electron_coefficient_count, &
            multipole_rank, bra_csf_column_index, ket_csf_row_index, orbital_a, &
            & orbital_b,packed_orbital_label,angular_coefficient_index,orbital_c, &
            orbital_d, orbital_swap_count, orbital_swap_temporary, first_orbital_pair_label, second_orbital_pair_label, &
                & distinct_radial_integral_count
        real(real64) :: one_electron_shell_coefficients(max_orbitals)
        real(real64) :: two_electron_angular_coefficient
        logical :: is_direct_monopole_integral, increment_matrix_position
        integer(int64) :: stage_start_count, packed_orbital_label_wide, retained_columns
        integer(int64) :: local_sorted_counts(2), block_sorted_counts(2)
        integer :: reduction_status
        type(csf_progress_reporter) :: progress
        ! Track this rank's contribution count separately for each V channel.
        stage_start_count = stage_clock()
        allocate(two_electron_counts_by_rank(0:max_coulomb_multipole_rank), stat=storage_status)
        if (storage_status /= 0) error stop "compute_spin_angular_coefficients_mpi: cannot allocate two_electron_counts_by_rank"
        if (csf_count >= huge(0)-mpi_process_count) &
            call fail_input_io_mpi(0,mcp_temporary_units(30),"spin-angular CSF column loop exceeds integer range")
        first_bra_csf_column_index = 1 + mpi_rank
        matrix_element_position = 0
        one_electron_coefficient_count = 0
        two_electron_counts_by_rank = 0
        retained_columns = 0_int64
        if (reuse%block > 0) then
            matrix_element_position = int(reuse%shard%row_counts(reuse%block))
            ! The prefix's local sparse positions remain valid at the start of the new block.
            retained_columns = reuse%shard%column_counts(reuse%block)
            lbl_prefix%reused_pairs = retained_columns*(mpi_rank+1) + &
                retained_columns*(retained_columns-1)/2*mpi_process_count
            first_bra_csf_column_index = first_bra_csf_column_index + int(retained_columns*mpi_process_count)
        end if
        call manage_angular_coefficient_buffer (1)
        if (angular_record_trace_active) call write_angular_record_block(symmetry_block_index, csf_count, &
            & mpi_rank, mpi_process_count, orbital_count, orbital_index_radix, retained_columns, &
            & int(matrix_element_position, int64))
        if (angular_debug_flags(2) .or. angular_debug_flags(3)) then
            call ensure_debug_output()
            write (angular_debug_unit,'(/"From compute_spin_angular_coefficients_mpi:")')
        end if
        call record_stage("coefficient_buffer_allocation",symmetry_block_index,stage_start_count)
        stage_start_count = stage_clock()
        ! This rank owns columns mpi_rank+1, mpi_rank+1+mpi_process_count, and so on.
        do bra_csf_column_index = first_bra_csf_column_index, csf_count, mpi_process_count
            if (mpi_rank == 0) call progress%report("Angular coefficients", symmetry_block_index, &
                bra_csf_column_index, csf_count, distributed=.true.)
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
                                & symmetry_block_index, bra_csf_column_index, &
                                & retained_column_records(retained_record_index)%row, &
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
                if (diagonal_only .or. (use_first_order_restriction .and. &
                    & (ket_csf_row_index > active_csf_cutoffs(symmetry_block_index))) ) then
                    if (ket_csf_row_index /= bra_csf_column_index) cycle
                end if
                if (lbl_prefix%report_visits) lbl_prefix%generated_pairs = lbl_prefix%generated_pairs + 1
                ! Reserve a position immediately for the diagonal. An off-diagonal pair
                ! receives one position when its first retained contribution is emitted.
                if (ket_csf_row_index /= bra_csf_column_index) then
                    increment_matrix_position = .true.
                else
                    call increment_count(matrix_element_position,30)
                    increment_matrix_position = .false.
                end if
                if (ket_csf_row_index /= bra_csf_column_index) then
                    ! Compute T coefficients
                    if (detailed_stage_timing) detail_start = stage_clock()
                    call calculate_one_electron_scalar_coefficients(bra_csf_column_index,ket_csf_row_index,orbital_a,orbital_b, &
                        & one_electron_shell_coefficients)
                    if (detailed_stage_timing) call timing%one_electron%add(detail_start)
                    ! A rejected pair defines only orbital_a. Do not inspect the other outputs.
                    if (orbital_a /= 0) then
                        if (orbital_a /= orbital_b .and. &
                            abs(one_electron_shell_coefficients(1)) > angular_coefficient_cutoff) then
                            call increment_count(matrix_element_position,30)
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
                angular_coefficient_count = 0
                if (detailed_stage_timing) detail_start = stage_clock()
                call calculate_two_electron_angular_coefficients (bra_csf_column_index, ket_csf_row_index, &
                    & calculate_closed_shell_mcp, 0, 1)
                if (detailed_stage_timing) call timing%two_electron%add(detail_start)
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
                                call increment_count(matrix_element_position,30)
                                increment_matrix_position = .false.
                            end if
                            if (multipole_rank < 0 .or. multipole_rank > max_coulomb_multipole_rank) &
                                call fail_input_io_mpi(0,mcp_temporary_units(30),"spin-angular multipole channel out of range")
                            first_orbital_pair_label = orbital_a * orbital_index_radix + orbital_c
                            second_orbital_pair_label = orbital_b * orbital_index_radix + orbital_d
                            packed_orbital_label_wide = int(min(first_orbital_pair_label,second_orbital_pair_label),int64) * &
                                orbital_index_radix_squared + max(first_orbital_pair_label,second_orbital_pair_label)
                            if (packed_orbital_label_wide <= 0 .or. packed_orbital_label_wide > huge(packed_orbital_label)) &
                                call fail_input_io_mpi(0,mcp_temporary_units(32+multipole_rank), &
                                    "spin-angular orbital label exceeds integer range")
                            packed_orbital_label = int(packed_orbital_label_wide)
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
        end do
        call record_stage("pair_generation_and_buffering",symmetry_block_index,stage_start_count, &
            int(one_electron_coefficient_count,int64)+sum(int(two_electron_counts_by_rank,int64)),storage="disk")
        call timing%report(symmetry_block_index, include_cache=.false.)
        stage_start_count = stage_clock()
        call release_shared_csf()
        call manage_angular_coefficient_buffer (3)
        call record_stage("csf_and_pair_buffer_release",symmetry_block_index,stage_start_count)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) one_electron_coefficient_count, " T coefficients generated;"
            do multipole_rank = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) two_electron_counts_by_rank(multipole_rank)," V(k=",multipole_rank, &
                    & ") coefficients generated;"
            end do
        end if
        ! Convert channel 30 to the indexed shard's compact sparse records.

        stage_start_count = stage_clock()
        rewind(mcp_temporary_units(30), iostat=record_status, iomsg=record_message)
        if (record_status /= 0) &
            call fail_file_io("rewind temporary MCP channel", record_status, record_message, symmetry_block_index)
        call write_mcp_sparsity (write_mcp_sparsity_summary_mpi, matrix_element_position, angular_debug_flags(4), &
            & symmetry_block_index, mpi_rank, &
            & mpi_process_count, indexed_output, reuse)
        close(mcp_temporary_units(30), status = "DELETE", iostat=record_status, iomsg=record_message)
        if (record_status /= 0) &
            call fail_file_io("close temporary MCP channel", record_status, record_message, symmetry_block_index)
        call record_stage("sparse_structure_and_output",symmetry_block_index,stage_start_count, &
            & int(matrix_element_position,int64),storage="disk")
        ! Sort T contributions by packed radial-integral label.
        stage_start_count = stage_clock()
        rewind(mcp_temporary_units(31), iostat=record_status, iomsg=record_message)
        if (record_status /= 0) &
            call fail_file_io("rewind temporary MCP channel", record_status, record_message, symmetry_block_index)
        call sort_mcp_coefficients (31, (one_electron_coefficient_count), distinct_radial_integral_count, angular_debug_flags(2), &
            & symmetry_block_index, &
            indexed_output, reuse)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*) distinct_radial_integral_count, " I(ab) integrals;"
        end if
        close(mcp_temporary_units(31), status = "DELETE", iostat=record_status, iomsg=record_message)
        if (record_status /= 0) &
            call fail_file_io("close temporary MCP channel", record_status, record_message, symmetry_block_index)
        call record_stage("sort_and_output",symmetry_block_index,stage_start_count,int(one_electron_coefficient_count, &
            & int64),31,"disk")
        ! Sort each V multipole channel separately.
        do multipole_rank = 0, max_coulomb_multipole_rank
            stage_start_count = stage_clock()
            rewind(mcp_temporary_units(multipole_rank+32), iostat=record_status, iomsg=record_message)
            if (record_status /= 0) &
                call fail_file_io("rewind temporary MCP channel", record_status, record_message, symmetry_block_index)
            call sort_mcp_coefficients (multipole_rank+32, (two_electron_counts_by_rank(multipole_rank)), &
                & distinct_radial_integral_count, angular_debug_flags(3), symmetry_block_index, &
                indexed_output, reuse)
            if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
                write (summary_output_unit,*) "multipole_rank = ", multipole_rank, &
                    ", distinct Slater integrals = ", distinct_radial_integral_count
            end if
            close(mcp_temporary_units(multipole_rank+32), status = "DELETE", iostat=record_status, iomsg=record_message)
            if (record_status /= 0) &
                call fail_file_io("close temporary MCP channel", record_status, record_message, symmetry_block_index)
            call record_stage("sort_and_output",symmetry_block_index,stage_start_count, &
                & int(two_electron_counts_by_rank(multipole_rank),int64),multipole_rank+32,"disk")
        end do

        ! Reduce the T and V counts only after all local channels have been sorted and written.
        local_sorted_counts = [int(one_electron_coefficient_count,int64), sum(int(two_electron_counts_by_rank,int64))]
        call mpi_reduce(local_sorted_counts, block_sorted_counts, size(local_sorted_counts), mpi_integer8, mpi_sum, &
            0, mpi_comm_world, reduction_status)
        if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, indexed_output%unit, &
            "spin-angular sort summary reduction")
        if (mpi_rank == 0) then
            call report_sorted_coefficients(symmetry_block_index, block_sorted_counts(1), block_sorted_counts(2))
        end if
        if (associated(two_electron_counts_by_rank)) then
            deallocate(two_electron_counts_by_rank)
        else
            write(error_unit,'(a)') "compute_spin_angular_coefficients_mpi: two_electron_counts_by_rank is not allocated"
        end if
    contains

        subroutine store_contribution(mcp_channel_index, packed_integral_label, angular_coefficient)
            integer, intent(in) :: mcp_channel_index, packed_integral_label
            real(real64), intent(in) :: angular_coefficient
            if (detailed_stage_timing) detail_start = stage_clock()
            if (mcp_channel_index == 31) then
                call increment_count(one_electron_coefficient_count, mcp_channel_index)
            else
                call increment_count(two_electron_counts_by_rank(mcp_channel_index-32), mcp_channel_index)
            end if
            write(mcp_temporary_units(mcp_channel_index), iostat=record_status, iomsg=record_message) bra_csf_column_index, &
                matrix_element_position, &
                & packed_integral_label, angular_coefficient
            if (record_status /= 0) &
                call fail_file_io("Writing temporary MCP channel", record_status, record_message, symmetry_block_index)
            if (detailed_stage_timing) call timing%staging%add(detail_start)
        end subroutine

        subroutine increment_count(rank_local_count, mcp_channel_index)
            integer, intent(inout) :: rank_local_count
            integer, intent(in) :: mcp_channel_index
            ! The temporary records and the in-memory sort use default integers.
            if (rank_local_count >= huge(rank_local_count)-1) &
                call fail_input_io_mpi(0,mcp_temporary_units(mcp_channel_index), &
                "spin-angular rank-local position or channel count exceeds integer range")
            rank_local_count = rank_local_count + 1
        end subroutine increment_count
    end subroutine compute_spin_angular_coefficients_mpi
end module mcp_angular_coefficients_mpi
