module write_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_biorthogonal_mcp
contains

    ! Emit only inter-subshell transfers for this state.
    subroutine write_biorthogonal_mcp(state_name, state_side, written)
        use calculation_input_defaults, only: angular_output_dump_flag
        use biorthogonal_state_files, only: report_cache_hits, biorthogonal_cache_path
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use transfer_driver, only: generation, open_transfer_cache
        use biorthogonal_budget, only: transfer_budget
        use iso_fortran_env, only: int64, output_unit
        use grasp_parameters, only: max_orbitals
        use csf_basis_blocks, only: cumulative_csf_counts, basis_block_count
        use biorthogonal_subshell_layout,         only: kappa_group_count, &
            initial_kappa_group_by_orbital, final_kappa_group_by_orbital
        use mpi_state, only: mpi_process_count, mpi_rank
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_run_logging, only: csf_progress_reporter
        ! Procedure interfaces
        use biorthogonal_angular_cache, only: angular_cache_key, finish_cache_file
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: state_side
        integer, intent(out) :: written
        character(*), intent(in) :: state_name

        ! Local declarations
        type(angular_cache_key) :: cache_key
        integer :: kappa_group_by_orbital(max_orbitals)
        integer :: block_csf_count, first_block_csf_index, symmetry_block_index, bra_csf_index
        logical :: cache_available
        type(transfer_budget) :: plan
        type(generation) :: block
        type(csf_progress_reporter) :: progress
        integer(int64) :: local_sort_counts(0:basis_block_count+mpi_process_count)
        character(48) :: phase

        ! Reuse the angular cache when it matches the current calculation.
        written = 0
        call open_transfer_cache(state_name,state_side,cache_key,cache_available,plan)
        phase = "Biorthogonal "//trim(merge("initial", "final  ", state_side == 1))//" angular coefficients"
        local_sort_counts = 0
        if (cache_available) then
            local_sort_counts(basis_block_count+1+mpi_rank) = 1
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
        do symmetry_block_index = 1, basis_block_count
            progress = csf_progress_reporter()
            block_csf_count = cumulative_csf_counts(symmetry_block_index) - first_block_csf_index + 1
            call block%begin(kappa_group_count,plan)
            do bra_csf_index = mpi_rank+first_block_csf_index,cumulative_csf_counts(symmetry_block_index),mpi_process_count
                if (mpi_rank == 0) call progress%report(phase, symmetry_block_index, &
                    bra_csf_index - first_block_csf_index + 1, block_csf_count, distributed=.true.)
                call block%emit(state_side, first_block_csf_index, cumulative_csf_counts(symmetry_block_index), &
                    bra_csf_index, kappa_group_by_orbital)
            end do
            call block%write(symmetry_block_index,block_csf_count,plan)
            local_sort_counts(symmetry_block_index) = sum(block%counts)
            first_block_csf_index = cumulative_csf_counts(symmetry_block_index) + 1
        end do
        call finish_cache_file(biorthogonal_angular_unit, cache_key)
        call report_sorted_blocks()

    contains

        subroutine report_sorted_blocks()
            integer(int64) :: sort_counts(0:basis_block_count+mpi_process_count)
            integer :: reduction_status, block_index

            ! Cache hits contribute zero, so mixed reuse and rebuild runs follow the same collective.
            call mpi_reduce(local_sort_counts, sort_counts, size(local_sort_counts), mpi_integer8, mpi_sum, &
                0, mpi_comm_world, reduction_status)
            if (reduction_status /= mpi_success) call fail_input_io_mpi(reduction_status, biorthogonal_angular_unit, &
                "biorthogonal angular sort summary reduction")
            if (mpi_rank /= 0) return
            call report_cache_hits(biorthogonal_cache_path(state_name), sort_counts(basis_block_count+1:))
            if (sort_counts(0) == 0) return
            if (angular_output_dump_flag == 1) written = int(sort_counts(0))
            do block_index = 1, basis_block_count
                write (output_unit, "(2a,i0,a,/,a,i0,/,a,i0,a,i0)") trim(phase), " block ", block_index, &
                    " sorted", "one-electron coefficients = ", sort_counts(block_index), &
                    "ranks rebuilt             = ", sort_counts(0), "/", mpi_process_count
            end do
            flush (output_unit)
        end subroutine report_sorted_blocks
    end subroutine write_biorthogonal_mcp
end module write_biorthogonal_mcp_interface
