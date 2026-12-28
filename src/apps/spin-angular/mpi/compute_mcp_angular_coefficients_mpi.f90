! Generate this rank's angular contributions to one spin-angular symmetry block.
module mcp_angular_coefficients_mpi
    use mpi_f08, only: mpi_comm
    use angular_sort_budget, only: sort_policy, sort_limits
    use angular_sort_budget_mpi, only: plan_sort_budget
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: compute_spin_angular_coefficients_mpi
contains

    ! For each retained CSF pair, generate scalar T(ab) and Coulomb V^k(abcd) contributions.
    ! The orbital indices a, b, c and d label the radial integral of multipole rank k.
    subroutine compute_spin_angular_coefficients_mpi(symmetry_block_index,output,reuse,memory_domain,report_mode,policy)
        use angular_output, only: angular_writer, angular_parent
        use angular_window_writer, only: window_builder
        use angular_window_prefix, only: import_window_prefix
        use level_symmetry_metadata, only: packed_block_symmetries
        ! Module dependencies
        use terminal_output, only: report_sorted_coefficients, report_pair_counts
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_run_logging, only: csf_progress_reporter
        use mcp_generation_options, only: angular_coefficient_cutoff
        use calculation_file_units, only: summary_output_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: int64, real64
        use rangular_profile, only: stage_clock, record_stage, pair_loop_profile, detailed_stage_timing
        use angular_scratch, only: reserve_position
        use angular_columns, only: sparse_columns
        use angular_lifetime, only: angular_boundary
        use grasp_parameters,   only:  max_orbitals, orbital_index_radix
        use mpi_state,           only:  mpi_rank, mpi_process_count
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum

        ! Procedure interfaces
        use write_mcp_sparsity_summary_mpi_interface, only: write_mcp_sparsity_summary_mpi

        ! Module dependencies
        use angular_record_trace, only: angular_record_trace_active, write_angular_record_block, &
            write_angular_record
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        use angular_coefficient_buffer_state,  only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use debug_output_settings,   only: angular_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use csf_block_cutoffs,    only: active_csf_cutoffs
        use mcp_generation_options,     only: max_coulomb_multipole_rank, diagonal_only, use_first_order_restriction
        use orbital_csf_basis, only: csf_count, orbital_count
        use mpi_shared_csf_descriptors, only: release_shared_csf, local_csf_ranks,resident_csf_bytes
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        type(mpi_comm), intent(in) :: memory_domain
        type(sort_policy), intent(in) :: policy
        integer, intent(in) :: symmetry_block_index,report_mode
        type(angular_writer), target, intent(inout) :: output
        type(angular_parent), intent(inout) :: reuse
        integer(int64) :: reused_pairs, generated_pairs

        ! Local constants
        integer, parameter :: orbital_index_radix_squared = orbital_index_radix*orbital_index_radix

        ! Local declarations
        integer(int64) :: detail_start, sorted_groups(2)
        type(pair_loop_profile) :: timing
        type(window_builder) :: tiles
        type(sparse_columns) :: structure
        type(sort_limits) :: limits
        integer(int64) :: generated(31:32+max_coulomb_multipole_rank)
        integer :: channel
        integer :: first_bra_csf_column_index,first_ket_csf_row_index, matrix_element_position, &
            multipole_rank, bra_csf_column_index, ket_csf_row_index, orbital_a, &
            & orbital_b,packed_orbital_label,angular_coefficient_index,orbital_c, &
            orbital_d, orbital_swap_count, orbital_swap_temporary, first_orbital_pair_label, second_orbital_pair_label
        real(real64) :: one_electron_shell_coefficients(max_orbitals)
        real(real64) :: two_electron_angular_coefficient
        logical :: is_direct_monopole_integral, increment_matrix_position
        integer(int64) :: stage_start_count, packed_orbital_label_wide, retained_columns
        integer(int64) :: local_sorted_counts(4), block_sorted_counts(4)
        integer :: reduction_status
        type(csf_progress_reporter) :: progress
        ! Track this rank's contribution count separately for each V channel.
        stage_start_count = stage_clock()
        if (csf_count >= huge(0)-mpi_process_count) &
            call fail_input_io_mpi(0,output%stream%handle(), "spin-angular CSF column loop exceeds integer range")
        first_bra_csf_column_index = 1 + mpi_rank
        matrix_element_position = 0
        retained_columns = 0_int64
        reused_pairs = 0
        generated_pairs = 0
        call output%begin_block(symmetry_block_index,csf_count,packed_block_symmetries(symmetry_block_index), &
            active_csf_cutoffs(symmetry_block_index))
        generated = 0
        ! Agree the window budget before the unequal local pair loops.
        call plan_sort_budget(memory_domain,report_mode,policy,symmetry_block_index,size(generated), &
            mpi_rank,mpi_process_count,csf_count,local_csf_ranks,output%sort_capacity,applied=limits)
        call tiles%start(output%header,output%current,symmetry_block_index,limits%applied,structure,output%stream)
        if (reuse%block > 0) then
            retained_columns = reuse%dataset%file%blocks(reuse%block)%local_columns
            reused_pairs = retained_columns*(mpi_rank+1) + retained_columns*(retained_columns-1)/2*mpi_process_count
            call import_window_prefix(tiles,output,reuse,structure)
            first_bra_csf_column_index = first_bra_csf_column_index+int(retained_columns)*mpi_process_count
            matrix_element_position = structure%count
        end if
        call manage_angular_coefficient_buffer(1,rank=mpi_rank,block=symmetry_block_index)
        if (angular_record_trace_active) call write_angular_record_block(symmetry_block_index, csf_count, &
            & mpi_rank, mpi_process_count, orbital_count, orbital_index_radix, retained_columns, &
            & int(matrix_element_position, int64))
        if (angular_debug_flags(2) .or. angular_debug_flags(3)) then
            call ensure_debug_output()
            write (angular_debug_unit,'(/"From compute_spin_angular_coefficients_mpi:")')
        end if
        call record_stage("coefficient_buffer_allocation",symmetry_block_index,stage_start_count)
        stage_start_count = stage_clock()
        ! Plan 0024 [block-entry] Rank zero reports and flushes its first column before visiting any of its pairs.
        ! This rank owns columns mpi_rank+1, mpi_rank+1+mpi_process_count, and so on.
        do bra_csf_column_index = first_bra_csf_column_index, csf_count, mpi_process_count
            if (mpi_rank == 0) call progress%report("Angular coefficients", symmetry_block_index, &
                bra_csf_column_index, csf_count, distributed=.true.)
            first_ket_csf_row_index = 1
            ! Visit the stored half of the matrix. Beyond the cutoff, keep only the diagonal.
            do ket_csf_row_index = first_ket_csf_row_index, bra_csf_column_index
                if (diagonal_only .or. (use_first_order_restriction .and. &
                    & (ket_csf_row_index > active_csf_cutoffs(symmetry_block_index))) ) then
                    if (ket_csf_row_index /= bra_csf_column_index) cycle
                end if
                if (allocated(reuse%blocks)) generated_pairs = generated_pairs+1
                ! Reserve a position immediately for the diagonal. An off-diagonal pair
                ! receives one position when its first retained contribution is emitted.
                if (ket_csf_row_index /= bra_csf_column_index) then
                    increment_matrix_position = .true.
                else
                    call reserve_position(structure,symmetry_block_index,bra_csf_column_index, &
                        ket_csf_row_index,matrix_element_position,timing%staging)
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
                            call reserve_position(structure,symmetry_block_index,bra_csf_column_index, &
                                ket_csf_row_index,matrix_element_position,timing%staging)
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
                                call reserve_position(structure,symmetry_block_index,bra_csf_column_index, &
                                    ket_csf_row_index,matrix_element_position,timing%staging)
                                increment_matrix_position = .false.
                            end if
                            if (multipole_rank < 0 .or. multipole_rank > max_coulomb_multipole_rank) &
                                call fail_input_io_mpi(0,output%stream%handle(), "spin-angular multipole channel out of range")
                            first_orbital_pair_label = orbital_a * orbital_index_radix + orbital_c
                            second_orbital_pair_label = orbital_b * orbital_index_radix + orbital_d
                            packed_orbital_label_wide = int(min(first_orbital_pair_label,second_orbital_pair_label),int64) * &
                                orbital_index_radix_squared + max(first_orbital_pair_label,second_orbital_pair_label)
                            if (packed_orbital_label_wide <= 0 .or. packed_orbital_label_wide > huge(packed_orbital_label)) &
                                call fail_input_io_mpi(0,output%stream%handle(), "spin-angular orbital label exceeds integer range")
                            packed_orbital_label = int(packed_orbital_label_wide)
                            call store_contribution(32+multipole_rank, packed_orbital_label, two_electron_angular_coefficient)
                        end if
                    end if
                end do
                if (structure%pending==tiles%width) &
                    call tiles%flush(output%header,output%current,structure,output%stream,output%staging_path)
            end do
        end do
        call record_stage("pair_generation_and_buffering",symmetry_block_index,stage_start_count, &
            sum(generated),storage="window")
        call angular_boundary("pairs_done",output,tiles,structure,shared_bytes=resident_csf_bytes())
        call timing%report(symmetry_block_index, include_cache=.false.)
        stage_start_count = stage_clock()
        call release_shared_csf()
        call manage_angular_coefficient_buffer (3)
        call record_stage("csf_and_pair_buffer_release",symmetry_block_index,stage_start_count)
        call angular_boundary("csf_released",output,tiles,structure)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) generated(31), " T coefficients generated;"
            do multipole_rank = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) generated(32+multipole_rank)," V(k=",multipole_rank, &
                    & ") coefficients generated;"
            end do
        end if
        stage_start_count = stage_clock()
        call structure%finish(matrix_element_position)
        call tiles%finish(output%header,output%current,structure,output%stream,output%staging_path,output%labels)
        if (sum(generated)+tiles%retained/=output%current%contribution_count) &
            call fail_file_io("Window generation",0,"Incorrect contribution count",symmetry_block_index)
        call structure%release()
        call write_mcp_sparsity_summary_mpi(angular_debug_flags(4),structure%count,csf_count,symmetry_block_index)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            associate(bounds=>output%current%channel_offsets)
                write(summary_output_unit,*) bounds(2)," I(ab) integrals;"
                do channel=32,32+max_coulomb_multipole_rank
                    write(summary_output_unit,*) "multipole_rank = ",channel-32,", distinct Slater integrals = ", &
                        bounds(channel-29)-bounds(channel-30)
                end do
            end associate
        end if
        sorted_groups(1)=output%current%channel_offsets(2)
        sorted_groups(2)=output%current%group_count-sorted_groups(1)
        call output%close_block()
        call record_stage("write_angular_block",symmetry_block_index,stage_start_count,storage="ANG-CSFS")
        call angular_boundary("block_done",output,tiles,structure)
        if (allocated(reuse%blocks)) call report_pair_counts("LBL",symmetry_block_index,mpi_rank,reused_pairs, &
            "regular_pair_visits",generated_pairs)
        ! Reduce the T and V counts only after all local channels have been sorted and written.
        local_sorted_counts = [generated(31), sum(generated(32:)), sorted_groups]
        call mpi_reduce(local_sorted_counts, block_sorted_counts, size(local_sorted_counts), mpi_integer8, mpi_sum, &
            0, mpi_comm_world, reduction_status)
        if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, output%stream%handle(), &
            "spin-angular sort summary reduction")
        if (mpi_rank == 0) then
            call report_sorted_coefficients(symmetry_block_index, block_sorted_counts(1), block_sorted_counts(2), &
                block_sorted_counts(3:4))
        end if
    contains
        subroutine store_contribution(channel_index, label, coefficient)
            integer, intent(in) :: channel_index, label
            real(real64), intent(in) :: coefficient
            if (detailed_stage_timing) detail_start = stage_clock()
            call tiles%append(structure,bra_csf_column_index,ket_csf_row_index,matrix_element_position, &
                channel_index,label,coefficient)
            generated(channel_index)=generated(channel_index)+1
            if (detailed_stage_timing) call timing%staging%add(detail_start)
        end subroutine
    end subroutine compute_spin_angular_coefficients_mpi

end module mcp_angular_coefficients_mpi
