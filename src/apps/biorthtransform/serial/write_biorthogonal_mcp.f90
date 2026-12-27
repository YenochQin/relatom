module write_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_biorthogonal_mcp
contains

    ! Emit only inter-subshell transfers for this state.
    subroutine write_biorthogonal_mcp(state_name, state_side, written)
        use biorthogonal_transfers, only: emit_transfer_row
        use biorthogonal_profile, only: profile_enabled, start_profile, report_cache, report_generation
        use calculation_input_defaults, only: angular_output_dump_flag
        use biorthogonal_state_files, only: report_cache_hits, biorthogonal_cache_path
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use biorthogonal_staging, only: begin_staging
        use biorthogonal_budget, only: transfer_budget,serial_budget
        use iso_fortran_env, only: int64, output_unit
        use grasp_parameters, only: max_orbitals
        use csf_basis_blocks, only: cumulative_csf_counts, basis_block_count
        use biorthogonal_angular_cache, only: start_cache_block, cache_offsets, cache_output
        use biorthogonal_subshell_layout,         only: kappa_group_count, max_biorthogonal_kappa_groups, &
            initial_kappa_group_by_orbital, final_kappa_group_by_orbital
        use csf_progress, only: csf_progress_reporter
        ! Procedure interfaces
        use biorthogonal_angular_cache, only: angular_cache_key, finish_cache_file
        use open_biorthogonal_angular_cache_interface, only: open_biorthogonal_angular_cache
        use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: state_side
        integer, intent(out) :: written
        character(*), intent(in) :: state_name

        ! Local declarations
        integer(int64) :: visited_pairs, angular_calls
        type(angular_cache_key) :: cache_key
        integer(int64) :: coefficient_counts_by_group(max_biorthogonal_kappa_groups)
        integer :: kappa_group_by_orbital(max_orbitals)
        integer :: block_csf_count, first_block_csf_index, symmetry_block_index, bra_csf_index
        logical :: cache_available
        type(transfer_budget) :: plan
        type(csf_progress_reporter) :: progress
        character(48) :: phase

        ! Reuse the angular cache when it matches the current calculation.
        written = 0
        call start_profile(state_side, 0)
        call open_biorthogonal_angular_cache(state_name, state_side, cache_key, cache_available)
        if (profile_enabled) call report_cache(cache_available, angular_output_dump_flag == 1)
        plan = serial_budget(state_side,cache_available)
        if (cache_available) then
            call report_cache_hits(biorthogonal_cache_path(state_name), [1_int64])
            return
        end if

        phase = "Biorthogonal "//trim(merge("initial", "final  ", state_side == 1))//" angular coefficients"
        if (state_side == 1) then
            kappa_group_by_orbital(:max_orbitals) = initial_kappa_group_by_orbital(:max_orbitals)
        else
            kappa_group_by_orbital(:max_orbitals) = final_kappa_group_by_orbital(:max_orbitals)
        end if

        first_block_csf_index = 1
        do symmetry_block_index = 1, basis_block_count
            progress = csf_progress_reporter()
            block_csf_count = cumulative_csf_counts(symmetry_block_index) - first_block_csf_index + 1
            call plan%begin_block()
            call begin_staging(kappa_group_count,plan%limit)
            ! Initialize the counters for the total number of T coefficients
            coefficient_counts_by_group(:max_biorthogonal_kappa_groups) = 0
            visited_pairs = 0
            angular_calls = 0
            do bra_csf_index = first_block_csf_index, cumulative_csf_counts(symmetry_block_index)
                call progress%report(phase, symmetry_block_index, bra_csf_index - first_block_csf_index + 1, block_csf_count)
                call emit_transfer_row(state_side, first_block_csf_index, cumulative_csf_counts(symmetry_block_index), &
                    bra_csf_index, kappa_group_by_orbital, coefficient_counts_by_group, visited_pairs, angular_calls)
            end do
            call start_cache_block(symmetry_block_index,block_csf_count)
            call sort_biorthogonal_mcp(coefficient_counts_by_group(:kappa_group_count),symmetry_block_index, &
                cache_output,cache_offsets(1:,symmetry_block_index),plan)
            if (profile_enabled) call report_generation(symmetry_block_index, block_csf_count, visited_pairs, &
                angular_calls, coefficient_counts_by_group(:kappa_group_count))
            first_block_csf_index = cumulative_csf_counts(symmetry_block_index) + 1
            write (output_unit, "(2a,i0,a,/,a,i0)") trim(phase), " block ", symmetry_block_index, &
                " sorted", "one-electron coefficients = ", sum(int(coefficient_counts_by_group,int64))
            flush (output_unit)
        end do
        call finish_cache_file(biorthogonal_angular_unit, cache_key)
        if (angular_output_dump_flag == 1) written = 1
        return
    end subroutine write_biorthogonal_mcp
end module write_biorthogonal_mcp_interface
