module write_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_biorthogonal_mcp
contains

    ! Compute and store the scalar one-electron angular coefficients for a state's CSF basis.
    subroutine write_biorthogonal_mcp(state_name, startup_directory, state_side, global_trace_level, unused_mixing_file_kind)
        ! Module dependencies
        use biorthogonal_subshell_layout, only: kappa_coefficient_units
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use, intrinsic :: iso_fortran_env, only: int64, output_unit, real64, error_unit
        use grasp_parameters,   only: max_orbitals, orbital_index_radix
        use transition_basis_blocks, only: cumulative_csf_counts, transition_block_count
        use orbital_csf_basis,           only: csf_count, orbital_count, orbital_kappa
        use biorthogonal_transition_selection, only: selected_initial_two_j_plus_one, selected_final_two_j_plus_one, &
            selected_initial_j_count, selected_final_j_count, restrict_j_symmetries_flag
        use biorthogonal_orbital_order, only: final_orbital_order_code, initial_orbital_order_code
        use biorthogonal_subshell_layout,         only: kappa_group_count, max_biorthogonal_kappa_groups, &
            initial_kappa_group_by_orbital, final_kappa_group_by_orbital
        use mpi_state, only: mpi_process_count, mpi_rank
        use mpi_f08, only: mpi_comm_world, mpi_integer8, mpi_reduce, mpi_success, mpi_sum
        use mpi_io_errors, only: fail_input_io_mpi
        use mpi_run_logging, only: csf_progress_reporter
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        use csf_quantum_queries, only: csf_total_j_code

        ! Procedure interfaces
        use biorthogonal_angular_cache, only: angular_cache_key, finish_cache_file
        use open_biorthogonal_angular_cache_interface, only: open_biorthogonal_angular_cache
        use sort_biorthogonal_mcp_interface, only: sort_biorthogonal_mcp
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: state_side
        integer, intent(in) :: global_trace_level
        integer  :: unused_mixing_file_kind
        character(*), intent(in) :: state_name
        character(*), intent(in) :: startup_directory

        ! Local constants
        integer, parameter :: nvmax = 100
        integer, parameter :: orbital_label_radix_squared = orbital_index_radix*orbital_index_radix
        real(real64), parameter :: coefficient_magnitude_cutoff = 1.0e-10_real64

        ! Local declarations
        type(angular_cache_key) :: cache_key
        integer :: coefficient_counts_by_group(max_biorthogonal_kappa_groups)
        integer :: kappa_group_by_orbital(max_orbitals)
        integer :: block_csf_count, local_trace_level, trace_level, operator_rank, operator_parity_sign, &
            & first_block_csf_index, symmetry_block_index, scratch_group_index, &
            bra_csf_index, ket_csf_index, selected_symmetry_index, bra_orbital_index, ket_orbital_index, packed_orbital_pair, &
                & first_record_csf_index, second_record_csf_index, coefficient_group_index
        integer :: diagonal_orbital_index
        real(real64) :: shell_coefficients(max_orbitals)
        logical   :: include_csf_pair, cache_available
        type(csf_progress_reporter) :: progress
        integer(int64) :: local_sort_counts(0:transition_block_count)
        character(48) :: phase

        local_trace_level = 0
        trace_level = max(global_trace_level,local_trace_level)
        trace_level = 0
        ! Set the rank (zero) and parity (even) for the one-particle
        ! coefficients
        operator_rank = 0
        operator_parity_sign = 1
        ! Reuse the angular cache when it matches the current calculation.
        call open_biorthogonal_angular_cache(state_name, state_side, cache_key, cache_available)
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
            do bra_csf_index = mpi_rank+first_block_csf_index,cumulative_csf_counts(symmetry_block_index),mpi_process_count
                if (mpi_rank == 0) call progress%report(phase, symmetry_block_index, &
                    bra_csf_index - first_block_csf_index + 1, block_csf_count, distributed=.true.)
                do ket_csf_index = first_block_csf_index, cumulative_csf_counts(symmetry_block_index)
                    if (restrict_j_symmetries_flag == 1) then
                        include_csf_pair = .false.
                        if (state_side == 1) then
                            do selected_symmetry_index = 1, selected_initial_j_count
                                if (csf_total_j_code(bra_csf_index) /= selected_initial_two_j_plus_one(selected_symmetry_index &
                                    )) cycle
                                include_csf_pair = .true.
                            end do
                        else
                            do selected_symmetry_index = 1, selected_final_j_count
                                if (csf_total_j_code(bra_csf_index) /= selected_final_two_j_plus_one(selected_symmetry_index)) cycle
                                include_csf_pair = .true.
                            end do
                        end if
                    else
                        include_csf_pair = .true.
                    end if

                    if (.not.include_csf_pair) cycle

                    call calculate_one_electron_scalar_coefficients(bra_csf_index,ket_csf_index,bra_orbital_index, &
                        & ket_orbital_index, &
                        & shell_coefficients)
                    if (bra_orbital_index == 0) cycle
                    if (bra_orbital_index == ket_orbital_index) then
                        do diagonal_orbital_index = 1, orbital_count
                            ! Store occupations with magnitude above the cutoff.
                            if (abs(shell_coefficients(diagonal_orbital_index)) <= coefficient_magnitude_cutoff) cycle
                            coefficient_counts_by_group(kappa_group_by_orbital(diagonal_orbital_index)) = &
                                & coefficient_counts_by_group(kappa_group_by_orbital(diagonal_orbital_index)) + 1
                            packed_orbital_pair = diagonal_orbital_index*orbital_index_radix + diagonal_orbital_index
                            write (kappa_coefficient_units(kappa_group_by_orbital(diagonal_orbital_index))) bra_csf_index - &
                                & first_block_csf_index + 1, ket_csf_index - first_block_csf_index &
                                & + 1, packed_orbital_pair&
                                , shell_coefficients(diagonal_orbital_index)
                        end do
                    else
                        if (abs(shell_coefficients(1))>coefficient_magnitude_cutoff .and. &
                            & orbital_kappa(bra_orbital_index)==orbital_kappa( &
                            & ket_orbital_index)) then
                            coefficient_counts_by_group(kappa_group_by_orbital(bra_orbital_index)) = &
                                & coefficient_counts_by_group(kappa_group_by_orbital(bra_orbital_index)) + 1
                            if (initial_orbital_order_code==0 .and. final_orbital_order_code==0) then
                                ! Pack the orbital pair in its normal order.
                                packed_orbital_pair = bra_orbital_index*orbital_index_radix + ket_orbital_index
                                first_record_csf_index = bra_csf_index - first_block_csf_index + 1
                                second_record_csf_index = ket_csf_index - first_block_csf_index + 1
                            else if (initial_orbital_order_code==1 .and. final_orbital_order_code==1) then
                                ! Swap the orbital and CSF indices for reversed ordering.
                                packed_orbital_pair = ket_orbital_index*orbital_index_radix + bra_orbital_index
                                first_record_csf_index = ket_csf_index - first_block_csf_index + 1
                                second_record_csf_index = bra_csf_index - first_block_csf_index + 1
                            else
                                write (error_unit, *) "Incompatible orbital order codes: initial_orbital_order_code = ", &
                                    initial_orbital_order_code, ", final_orbital_order_code = ", final_orbital_order_code
                                stop
                            end if
                            write (kappa_coefficient_units(kappa_group_by_orbital(bra_orbital_index))) &
                                & first_record_csf_index, second_record_csf_index, packed_orbital_pair, shell_coefficients(1)
                        end if
                    end if
                end do
            end do

            ! Sort the angular records by orbital pair within each kappa.
            do coefficient_group_index = 1, kappa_group_count
                if (coefficient_counts_by_group(coefficient_group_index) > 0) then
                    call sort_biorthogonal_mcp (coefficient_group_index, &
                        & coefficient_counts_by_group(coefficient_group_index), state_side, state_name, kappa_group_count, &
                        process_layout=[mpi_process_count, mpi_rank])
                else
                    if (coefficient_group_index == 1) write (biorthogonal_angular_unit) csf_count, orbital_count, kappa_group_count
                    write (biorthogonal_angular_unit) coefficient_counts_by_group(coefficient_group_index), &
                        & coefficient_counts_by_group(coefficient_group_index)
                end if
            end do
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
