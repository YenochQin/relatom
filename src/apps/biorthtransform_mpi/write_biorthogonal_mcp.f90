module write_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_biorthogonal_mcp
contains

    ! Emit only inter-subshell transfers for this state.
    subroutine write_biorthogonal_mcp(state_name, state_side)
        use biorthogonal_transfers, only: emit_transfer_row
        use biorthogonal_profile, only: profile_enabled, start_profile, report_cache, report_generation
        use calculation_input_defaults, only: angular_output_dump_flag
        use biorthogonal_subshell_layout, only: kappa_coefficient_units, biorthogonal_angular_unit
        use iso_fortran_env, only: int64, output_unit
        use grasp_parameters, only: max_orbitals
        use transition_basis_blocks, only: cumulative_csf_counts, transition_block_count
        use orbital_csf_basis, only: csf_count, orbital_count
        use biorthogonal_subshell_layout,         only: kappa_group_count, max_biorthogonal_kappa_groups, &
            initial_kappa_group_by_orbital, final_kappa_group_by_orbital
        use mpi_state, only: mpi_process_count, mpi_rank
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_run_logging, only: csf_progress_reporter
        ! Procedure interfaces
        use biorthogonal_angular_cache, only: angular_cache_key, finish_cache_file
        use open_biorthogonal_angular_cache_interface, only: open_biorthogonal_angular_cache
        use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: state_side
        character(*), intent(in) :: state_name

        ! Local declarations
        integer(int64) :: visited_pairs, angular_calls
        type(angular_cache_key) :: cache_key
        integer :: coefficient_counts_by_group(max_biorthogonal_kappa_groups)
        integer :: kappa_group_by_orbital(max_orbitals)
        integer :: block_csf_count, first_block_csf_index, symmetry_block_index, scratch_group_index, &
            bra_csf_index, coefficient_group_index
        logical :: cache_available
        type(csf_progress_reporter) :: progress
        integer(int64) :: local_sort_counts(0:transition_block_count)
        character(48) :: phase

        ! Reuse the angular cache when it matches the current calculation.
        call start_profile(state_side, mpi_rank)
        call open_biorthogonal_angular_cache(state_name, state_side, cache_key, cache_available)
        if (profile_enabled) call report_cache(cache_available, angular_output_dump_flag == 1)
        phase = "Biorthogonal "//trim(merge("initial", "final  ", state_side == 1))//" angular coefficients"
        local_sort_counts = 0
        if (cache_available) then
            call report_sorted_blocks()
            return
        end if
        local_sort_counts(0) = 1

        if (state_side == 1) then
            kappa_group_by_orbital(:max_orbitals) = initial_kappa_group_by_orbital(:max_orbitals)
        else
            kappa_group_by_orbital(:max_orbitals) = final_kappa_group_by_orbital(:max_orbitals)
        end if

        first_block_csf_index = 1
        do symmetry_block_index = 1, transition_block_count
            progress = csf_progress_reporter()
            block_csf_count = cumulative_csf_counts(symmetry_block_index) - first_block_csf_index + 1
            ! Open a scratch file for the angular records of each kappa.
            do scratch_group_index = 1, kappa_group_count
                block
                    use input_error_handling, only: fail_file_io
                    integer :: file_status
                    character(512) :: file_message
                    open(newunit=kappa_coefficient_units(scratch_group_index), status="scratch", form="unformatted", &
                        action="readwrite", iostat=file_status, iomsg=file_message)
                    if (file_status /= 0) call fail_file_io("Opening scratch file", file_status, file_message)
                end block
            end do
            ! Initialize the counters for the total number of T coefficients
            coefficient_counts_by_group(:max_biorthogonal_kappa_groups) = 0
            visited_pairs = 0
            angular_calls = 0
            do bra_csf_index = mpi_rank+first_block_csf_index,cumulative_csf_counts(symmetry_block_index),mpi_process_count
                if (mpi_rank == 0) call progress%report(phase, symmetry_block_index, &
                    bra_csf_index - first_block_csf_index + 1, block_csf_count, distributed=.true.)
                call emit_transfer_row(state_side, first_block_csf_index, cumulative_csf_counts(symmetry_block_index), &
                    bra_csf_index, kappa_group_by_orbital, coefficient_counts_by_group, visited_pairs, angular_calls)
            end do
            write(biorthogonal_angular_unit) csf_count, orbital_count, kappa_group_count
            ! Sort the angular records by orbital pair within each kappa.
            do coefficient_group_index = 1, kappa_group_count
                if (coefficient_counts_by_group(coefficient_group_index) > 0) then
                    call sort_biorthogonal_mcp (coefficient_group_index, &
                        & coefficient_counts_by_group(coefficient_group_index), symmetry_block_index)
                else
                    write (biorthogonal_angular_unit) coefficient_counts_by_group(coefficient_group_index), &
                        & coefficient_counts_by_group(coefficient_group_index)
                end if
            end do
            if (profile_enabled) call report_generation(symmetry_block_index, block_csf_count, visited_pairs, &
                angular_calls, coefficient_counts_by_group(:kappa_group_count))
            ! Close the angular files
            do coefficient_group_index = 1, kappa_group_count
                close(kappa_coefficient_units(coefficient_group_index))
            end do
            local_sort_counts(symmetry_block_index) = sum(int(coefficient_counts_by_group,int64))
            first_block_csf_index = cumulative_csf_counts(symmetry_block_index) + 1
        end do
        call finish_cache_file(biorthogonal_angular_unit, cache_key)
        call report_sorted_blocks()

    contains

        subroutine report_sorted_blocks()
            integer(int64) :: sort_counts(0:transition_block_count)
            integer :: reduction_status, block_index

            ! Cache hits contribute zero, so mixed reuse and rebuild runs follow the same collective.
            call mpi_reduce(local_sort_counts, sort_counts, size(local_sort_counts), mpi_integer8, mpi_sum, &
                0, mpi_comm_world, reduction_status)
            if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, biorthogonal_angular_unit, &
                "biorthogonal angular sort summary reduction")
            if (mpi_rank /= 0) return
            if (sort_counts(0) == 0) return
            do block_index = 1, transition_block_count
                write (output_unit, "(2a,i0,a,/,a,i0,/,a,i0,a,i0)") trim(phase), " block ", block_index, &
                    " sorted", "one-electron coefficients = ", sort_counts(block_index), &
                    "ranks rebuilt             = ", sort_counts(0), "/", mpi_process_count
            end do
            flush (output_unit)
        end subroutine report_sorted_blocks
    end subroutine write_biorthogonal_mcp
end module write_biorthogonal_mcp_interface
