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
    subroutine compute_spin_angular_coefficients(symmetry_block_index,output)
        use angular_output, only: angular_writer
        use angular_window_writer, only: window_builder
        use level_symmetry_metadata, only: packed_block_symmetries
        ! Module dependencies
        use terminal_output, only: report_sorted_coefficients
        use mcp_generation_options, only: angular_coefficient_cutoff
        use calculation_file_units, only: summary_output_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use csf_progress, only: csf_progress_reporter
        use iso_fortran_env, only: int64
        use rangular_profile, only: stage_clock, record_stage, pair_loop_profile, detailed_stage_timing
        use angular_scratch, only: reserve_position
        use angular_sort_budget, only: channel_capacity, read_sort_policy, sort_limits, sort_policy
        use angular_columns, only: sparse_columns
        use angular_lifetime, only: serial_descriptors,angular_boundary
        use rangular_reuse, only: reuse_requested, begin_reuse_block, end_reuse_block, load_reused_pair
        use grasp_parameters,   only:  max_orbitals, orbital_index_radix

        ! Procedure interfaces
        use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary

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
        use orbital_csf_basis,     only: csf_count, csf_subshell_occupations, orbital_count
        use csf_coupling_data,    only: csf_subshell_quantum_codes, csf_angular_codes
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: symmetry_block_index
        type(angular_writer), target, intent(inout) :: output
        integer, parameter :: mpi_rank=0, mpi_process_count=1
        ! Local constants
        integer, parameter :: orbital_index_radix_squared = orbital_index_radix*orbital_index_radix

        ! Local declarations
        type(csf_progress_reporter) :: progress
        integer(int64) :: detail_start, sorted_groups(2)
        type(pair_loop_profile) :: timing
        type(window_builder) :: tiles
        type(sparse_columns) :: structure
        type(sort_policy) :: policy
        type(sort_limits) :: limits
        integer(int64) :: generated(31:32+max_coulomb_multipole_rank)
        integer :: channel
        integer :: first_bra_csf_column_index,first_ket_csf_row_index,matrix_element_position, &
            & multipole_rank, &
            & bra_csf_column_index,ket_csf_row_index,orbital_a,orbital_b,packed_orbital_label,angular_coefficient_index,orbital_c, &
            orbital_d, orbital_swap_count, orbital_swap_temporary, first_orbital_pair_label, second_orbital_pair_label
        real(real64) :: one_electron_shell_coefficients(max_orbitals)
        real(real64) :: two_electron_angular_coefficient
        logical :: is_direct_monopole_integral, increment_matrix_position
        integer(int64) :: stage_start_count
        ! Count generated records without allocating per-channel payloads.
        stage_start_count = stage_clock()
        first_bra_csf_column_index = 1
        matrix_element_position = 0
        call output%begin_block(symmetry_block_index,csf_count,packed_block_symmetries(symmetry_block_index), &
            active_csf_cutoffs(symmetry_block_index))
        generated = 0
        policy = read_sort_policy()
        output%sort_capacity = channel_capacity(size(generated),1,mpi_rank,symmetry_block_index,policy,limits, &
            columns=csf_count)
        call tiles%start(output%header,output%current,symmetry_block_index,limits%applied,structure,output%stream)
        call manage_angular_coefficient_buffer(1,rank=mpi_rank,block=symmetry_block_index)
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
            first_ket_csf_row_index = 1
            ! Visit the stored half of the matrix. Beyond the cutoff, keep only the diagonal.
            do ket_csf_row_index = first_ket_csf_row_index, bra_csf_column_index
                if (diagonal_only .or. (use_first_order_restriction .and. (ket_csf_row_index > &
                    active_csf_cutoffs(symmetry_block_index))) ) then
                    if (ket_csf_row_index/=bra_csf_column_index) cycle
                end if
                ! Reserve a position immediately for the diagonal. An off-diagonal pair
                ! receives one position when its first retained contribution is emitted.
                if (ket_csf_row_index /= bra_csf_column_index) then
                    increment_matrix_position = .true.
                else
                    call reserve_position(structure,symmetry_block_index,bra_csf_column_index, &
                        ket_csf_row_index,matrix_element_position,timing%staging)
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
                                call reserve_position(structure,symmetry_block_index,bra_csf_column_index, &
                                    ket_csf_row_index,matrix_element_position,timing%staging)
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
                if (structure%pending==tiles%width) &
                    call tiles%flush(output%header,output%current,structure,output%stream,output%staging_path)
            end do
            call progress%report("Angular coefficients", symmetry_block_index, bra_csf_column_index, csf_count)
        end do
        call record_stage("pair_generation_and_buffering",symmetry_block_index,stage_start_count, &
            sum(generated),storage="window")
        call angular_boundary("pairs_done",output,tiles,structure)
        call timing%report(symmetry_block_index, include_cache=.true.)
        if (reuse_requested) call end_reuse_block(symmetry_block_index)
        stage_start_count = stage_clock()
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)
        call serial_descriptors%release()
        call manage_angular_coefficient_buffer (3)
        call record_stage("csf_and_pair_buffer_release", symmetry_block_index, stage_start_count)
        call angular_boundary("csf_released",output,tiles,structure)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) generated(31), " T coefficients generated;"
            do multipole_rank = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) generated(32+multipole_rank)," V(k=",multipole_rank, &
                    ") coefficients generated;"
            end do
        end if
        stage_start_count = stage_clock()
        call structure%finish(matrix_element_position)
        call tiles%finish(output%header,output%current,structure,output%stream,output%staging_path,output%labels)
        if (sum(generated)/=output%current%contribution_count) &
            call fail_file_io("Window generation",0,"Incorrect contribution count",symmetry_block_index)
        call structure%release()
        call write_mcp_sparsity_summary(angular_debug_flags(4),structure%count,csf_count,symmetry_block_index)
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
        call report_sorted_coefficients(symmetry_block_index, generated(31), &
            sum(generated(32:)), sorted_groups)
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
    end subroutine compute_spin_angular_coefficients
end module mcp_angular_coefficients
