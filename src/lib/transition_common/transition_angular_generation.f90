module transition_angular_generation
    use, intrinsic :: iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer, require_stream
    use binary_stream_codec, only: check_native_input
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_angular_coefficients, read_angular_block, sum_angular_sort_counts

    type, public :: transition_cache_result
        character(:), allocatable :: path
        integer :: written = 0
    end type

    abstract interface
        subroutine sum_angular_sort_counts(counts)
            import :: int64
            implicit none (type, external)
            integer(int64), intent(inout) :: counts(:)
        end subroutine sum_angular_sort_counts
    end interface
contains

    ! On a cache miss, generate angular records for every ordered block pair.
    ! Each MPI rank takes a cyclic subset of initial CSFs and pairs them with all final CSFs of that block.
    subroutine prepare_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit, &
        cache, process_layout, reduce_angular_counts)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use csf_progress, only: csf_progress_reporter
        use grasp_parameters,   only: orbital_index_radix, max_orbitals
        use transition_basis_blocks, only: initial_transition_block_count, final_transition_block_count, &
            initial_cumulative_csf_counts, final_cumulative_csf_counts
        use debug_output_settings,         only: angular_debug_flags
        use orbital_csf_basis, only: orbital_count
        use transition_off_diagonal_flags, only: different_j_only
        use transition_matrix_workspace, only: transition_multipole_rank, requested_multipole_codes

        ! Procedure interfaces
        use transition_angular_cache, only: open_cache, finish_cache
        use calculation_input_defaults, only: angular_output_dump_flag
        use biorthogonal_state_files, only: report_cache_hits

        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code
        use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients

        ! Procedure interfaces
        use sort_transition_angular_coefficients_interface, only: sort_transition_angular_coefficients
        implicit none (type, external)

        ! Arguments
        type(transition_cache_result), intent(out) :: cache
        integer, intent(out) :: transition_angular_unit, operator_parity
        integer, intent(in) :: transition_type_index
        character(*), intent(in) :: name(2)
        integer, intent(in), optional :: process_layout(2)
        procedure(sum_angular_sort_counts), optional :: reduce_angular_counts

        ! Local constants
        real(real64), parameter :: cutoff = 1.0e-10_real64

        ! Local declarations
        integer :: storage_status
        integer :: coefficient_scratch_unit
        type(stream_writer) :: output, scratch
        integer :: initial_block_index, final_block_index, first_initial_csf_index, &
            first_final_csf_index, &
            bra_csf_index, ket_csf_index, record_coefficient_count, orbital_index, ket_orbital_index
        integer :: process_count, process_rank, first_owned_csf_offset, final_csf_offset, initial_block_csf_count
        integer(int64), allocatable :: sort_counts(:)
        integer :: pair_index, last_pair
        logical :: unequal_j, cache_exists
        character(48) :: phase
        type(csf_progress_reporter) :: progress
        integer, allocatable :: record_integral_labels(:)
        real(real64), allocatable :: record_angular_coefficients(:)
        real(real64) :: shell_coefficients(max_orbitals)
        process_count = 1
        process_rank = -1
        if (present(process_layout)) then
            process_count = process_layout(1)
            process_rank = process_layout(2)
        end if
        transition_multipole_rank = abs(requested_multipole_codes(transition_type_index))
        operator_parity = isign(1,requested_multipole_codes(transition_type_index))
        write (phase, "(2a,i0,a)") "Transition ", merge("E", "M", operator_parity == (-1)**transition_multipole_rank), &
            transition_multipole_rank, " angular coefficients"
        call open_cache(name, requested_multipole_codes(transition_type_index), process_count, process_rank, &
            transition_angular_unit, cache_exists, output, cache%path)
        ! One reduction per multipole, even if only workers had a cache miss.
        last_pair = 1 + initial_transition_block_count * final_transition_block_count
        allocate(sort_counts(last_pair + process_count), source=0_int64)
        sort_counts(1) = merge(0_int64, 1_int64, cache_exists)
        if (cache_exists) then
            sort_counts(last_pair+1+max(0,process_rank)) = 1
            call report_sorted_coefficients(reduce_angular_counts)
            return
        end if
        unequal_j = different_j_only(requested_multipole_codes(transition_type_index))
        first_owned_csf_offset = max(0, process_rank)
        first_initial_csf_index = 1
        do initial_block_index = 1, initial_transition_block_count
            initial_block_csf_count = initial_cumulative_csf_counts(initial_block_index) - first_initial_csf_index + 1
            final_csf_offset = initial_cumulative_csf_counts(initial_transition_block_count)
            first_final_csf_index = final_csf_offset + 1
            do final_block_index = 1, final_transition_block_count
                pair_index = 1 + (initial_block_index-1)*final_transition_block_count + final_block_index
                progress = csf_progress_reporter()
                call scratch%open_scratch()
                call check_scratch()
                ! Buffer the orbital-pair contributions above the cutoff for one CSF pair at a time.
                allocate(record_integral_labels(orbital_count),record_angular_coefficients(orbital_count),stat=storage_status)
                if (storage_status /= 0) call allocation_error()

                do bra_csf_index = first_initial_csf_index + first_owned_csf_offset, &
                    initial_cumulative_csf_counts(initial_block_index), process_count
                    if (process_rank <= 0) call progress%report(phase, initial_block_index, &
                        bra_csf_index - first_initial_csf_index + 1, initial_block_csf_count, &
                        distributed=present(process_layout), final_block_index=final_block_index)
                    do ket_csf_index = first_final_csf_index, final_csf_offset + final_cumulative_csf_counts(final_block_index)
                        record_coefficient_count = 0

                        ! Apply the optional unequal-J filter before evaluating the one-electron tensor.
                        if (unequal_j) then
                            if (csf_total_j_code(bra_csf_index) == csf_total_j_code(ket_csf_index)) cycle
                        end if
                        call calculate_one_electron_tensor_coefficients(transition_multipole_rank,operator_parity, &
                            bra_csf_index,ket_csf_index, &
                            & orbital_index,ket_orbital_index, &
                            & shell_coefficients)
                        if (orbital_index /= 0) then
                            if (orbital_index == ket_orbital_index) then
                                do orbital_index = 1, orbital_count
                                    if (abs(shell_coefficients(orbital_index)) <= cutoff) cycle
                                    record_coefficient_count = record_coefficient_count + 1
                                    record_integral_labels(record_coefficient_count) = orbital_index*orbital_index_radix + &
                                        orbital_index
                                    record_angular_coefficients(record_coefficient_count) = shell_coefficients(orbital_index)
                                end do
                            else
                                if (abs(shell_coefficients(1)) > cutoff) then
                                    record_coefficient_count = record_coefficient_count + 1
                                    record_integral_labels(record_coefficient_count) = orbital_index*orbital_index_radix + &
                                        ket_orbital_index
                                    record_angular_coefficients(record_coefficient_count) = shell_coefficients(1)
                                end if
                            end if
                        end if
                        if (record_coefficient_count <= 0) cycle
                        ! Store one-based indices relative to each side's current block.
                        call scratch%append([bra_csf_index-first_initial_csf_index+1, &
                            ket_csf_index-first_final_csf_index+1,record_coefficient_count])
                        call scratch%append(record_integral_labels(:record_coefficient_count))
                        call scratch%append(record_angular_coefficients(:record_coefficient_count))
                        call check_scratch()
                        sort_counts(pair_index) = sort_counts(pair_index) + record_coefficient_count

                    end do
                end do
                deallocate(record_integral_labels,record_angular_coefficients)
                call scratch%release_unit(coefficient_scratch_unit)
                call check_scratch()
                call check_native_input(coefficient_scratch_unit,scratch%error)
                call check_scratch()
                call sort_transition_angular_coefficients(coefficient_scratch_unit,output,angular_debug_flags(2), &
                    initial_block_index,final_block_index,process_layout=process_layout)
                close(coefficient_scratch_unit,iostat=storage_status)
                if (storage_status /= 0) call output%fail("Close transition scratch","Close failed",storage_status)
                call require_stream(output)
                first_final_csf_index = final_csf_offset + final_cumulative_csf_counts(final_block_index) + 1
            end do
            first_initial_csf_index = initial_cumulative_csf_counts(initial_block_index) + 1
        end do
        call finish_cache(output,transition_angular_unit)
        call report_sorted_coefficients(reduce_angular_counts)

    contains

        subroutine check_scratch()
            if (scratch%error%code == 0) return
            call output%abort()
            call require_stream(scratch)
        end subroutine

        subroutine allocation_error()
            call scratch%abort()
            call output%fail("Allocate transition scratch","Insufficient memory",storage_status)
            call require_stream(output)
        end subroutine

        subroutine report_sorted_coefficients(reduce_counts)
            procedure(sum_angular_sort_counts), optional :: reduce_counts
            integer :: initial, final, slot

            ! A rank reusing its cache still joins the multipole summary with zero new coefficients.
            if (present(reduce_counts)) call reduce_counts(sort_counts)
            if (process_rank > 0) return
            call report_cache_hits(cache%path, sort_counts(last_pair+1:))
            if (sort_counts(1) == 0) return
            if (process_rank == 0 .and. .not. present(reduce_counts)) return
            if (angular_output_dump_flag == 1) cache%written = int(sort_counts(1))
            write (output_unit, "(2a,/,a,i0)") trim(phase), " sorted", "coefficients  = ", sum(sort_counts(2:last_pair))
            if (process_rank == 0) write (output_unit, "(a,i0,a,i0)") "ranks rebuilt = ", sort_counts(1), "/", process_count
            slot = 1
            do initial = 1, initial_transition_block_count
                do final = 1, final_transition_block_count
                    slot = slot + 1
                    write(output_unit, "(a,i0,a,i0,a,i0)") "  Blocks ", initial, " -> ", final, &
                        "  coefficients = ", sort_counts(slot)
                end do
            end do
            flush (output_unit)
        end subroutine report_sorted_coefficients
    end subroutine prepare_angular_coefficients

    subroutine read_angular_block(transition_angular_unit, initial_block, final_block, process_layout)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use grasp_parameters, only: orbital_index_radix
        use transition_basis_blocks, only: initial_cumulative_csf_counts, final_cumulative_csf_counts
        ! Module dependencies
        use orbital_csf_basis, only: orbital_count
        use transition_matrix_workspace, only: transition_matrix_capacity, &
            cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
            cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
            cached_forward_magnetic_elements, cached_reverse_magnetic_elements, &
            cached_first_orbital_indices, cached_second_orbital_indices, &
            transition_coefficient_capacity, transition_angular_coefficients, transition_bra_csf_indices, &
            transition_ket_csf_indices, stored_transition_integral_count, transition_integral_count, &
            transition_integral_coefficient_offsets, packed_transition_integral_labels, requested_multipole_count

        ! Procedure interfaces
        use resize_transition_matrix_arrays_interface, only: resize_transition_matrix_arrays
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: transition_angular_unit
        integer, intent(in) :: initial_block, final_block
        integer, optional, intent(in) :: process_layout(2)

        ! Local declarations
        integer :: matrix_integral_count, preceding_coefficient_count, status, header(4), layout(2), &
            stored_integral_index, packed_integral_label, record_pair_count, record_pair_index, nbra, nket
        matrix_integral_count = 0
        preceding_coefficient_count = 0
        nbra = initial_cumulative_csf_counts(initial_block)
        nket = final_cumulative_csf_counts(final_block)
        if (initial_block > 1) nbra = nbra-initial_cumulative_csf_counts(initial_block-1)
        if (final_block > 1) nket = nket-final_cumulative_csf_counts(final_block-1)
        read(transition_angular_unit,iostat=status) header
        if (status /= 0) call fail_file_io("Read TRN--ANG block",status,"Truncated header")
        if (any(header /= [initial_block,final_block,orbital_count,requested_multipole_count])) &
            call fail_file_io("Read TRN--ANG block",1,"Unexpected block identity")
        if (present(process_layout)) then
            read(transition_angular_unit,iostat=status) layout
            if (status /= 0) call fail_file_io("Read TRN--ANG layout",status,"Truncated rank layout")
            if (any(layout /= process_layout)) call fail_file_io("Read TRN--ANG layout",1,"Unexpected rank")
        end if
        read(transition_angular_unit,iostat=status) stored_transition_integral_count
        if (status /= 0) call fail_file_io("Read TRN--ANG groups",status,"Missing group count")
        if (stored_transition_integral_count < 0 .or. stored_transition_integral_count > orbital_count**2) &
            call fail_file_io("Read TRN--ANG groups",1,"Invalid group count")
        do stored_integral_index = 1, stored_transition_integral_count
            read(transition_angular_unit,iostat=status) packed_integral_label, record_pair_count
            if (status /= 0) call fail_file_io("Read TRN--ANG group",status,"Truncated group")
            if (record_pair_count < 1 .or. record_pair_count > huge(0)-preceding_coefficient_count .or. &
                record_pair_count > int(nbra,int64)*nket .or. &
                packed_integral_label/orbital_index_radix < 1 .or. packed_integral_label/orbital_index_radix > orbital_count .or. &
                mod(packed_integral_label,orbital_index_radix) < 1 .or. mod(packed_integral_label,orbital_index_radix) > &
                orbital_count) call fail_file_io("Read TRN--ANG group",1,"Invalid count or orbital label")
            matrix_integral_count = matrix_integral_count + 1
            if (matrix_integral_count >= transition_matrix_capacity) &
                call resize_transition_matrix_arrays (cached_first_orbital_indices, cached_second_orbital_indices, &
                    cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
                    cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
                    cached_forward_magnetic_elements, cached_reverse_magnetic_elements, &
                    packed_transition_integral_labels, transition_integral_coefficient_offsets, &
                    transition_matrix_capacity, 2, populated=matrix_integral_count-1)
            packed_transition_integral_labels(matrix_integral_count) = packed_integral_label
            ! Read configuration pairs and coefficients for this integral
            do while (record_pair_count + preceding_coefficient_count > transition_coefficient_capacity)
                call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
                    transition_angular_coefficients, transition_coefficient_capacity, 2, populated=preceding_coefficient_count)
            end do
            transition_integral_coefficient_offsets(matrix_integral_count) = preceding_coefficient_count
            read (transition_angular_unit,iostat=status) &
                (transition_bra_csf_indices(record_pair_index + preceding_coefficient_count), &
                transition_ket_csf_indices(record_pair_index + preceding_coefficient_count), &
                transition_angular_coefficients(record_pair_index + preceding_coefficient_count),record_pair_index=1, &
                    record_pair_count)
            if (status /= 0) call fail_file_io("Read TRN--ANG pairs",status,"Truncated coefficients")
            do record_pair_index=preceding_coefficient_count+1,preceding_coefficient_count+record_pair_count
                if (transition_bra_csf_indices(record_pair_index) < 1 .or. transition_bra_csf_indices(record_pair_index) > nbra &
                    .or. transition_ket_csf_indices(record_pair_index) < 1 &
                    .or. transition_ket_csf_indices(record_pair_index) > nket &
                    .or. .not.ieee_is_finite(transition_angular_coefficients(record_pair_index))) &
                    call fail_file_io("Read TRN--ANG pairs",1,"Invalid index or nonfinite coefficient")
            end do
            preceding_coefficient_count = preceding_coefficient_count + record_pair_count
        end do

        ! Offsets count preceding coefficients. The final sentinel gives the end of the last group.
        transition_integral_coefficient_offsets(matrix_integral_count+1) = preceding_coefficient_count
        transition_integral_count = matrix_integral_count
    end subroutine read_angular_block
end module transition_angular_generation
