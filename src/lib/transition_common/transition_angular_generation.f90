module transition_angular_generation
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_angular_coefficients, read_angular_block, sum_angular_sort_counts

    abstract interface
        subroutine sum_angular_sort_counts(counts)
            import :: int64
            implicit none (type, external)
            integer(int64), intent(inout) :: counts(2)
        end subroutine sum_angular_sort_counts
    end interface
contains

    ! On a cache miss, generate angular records for every ordered block pair.
    ! Each MPI rank takes a cyclic subset of initial CSFs and pairs them with all final CSFs of that block.
    subroutine prepare_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit, &
        process_layout, reduce_angular_counts)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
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
        use transition_angular_cache, only: transition_cache_key, open_cache

        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code
        use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients

        ! Procedure interfaces
        use sort_transition_angular_coefficients_interface, only: sort_transition_angular_coefficients
        implicit none (type, external)

        ! Arguments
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
        integer :: initial_block_index, final_block_index, record_coefficient_capacity, first_initial_csf_index, &
            first_final_csf_index, &
            bra_csf_index, ket_csf_index, record_coefficient_count, orbital_index, ket_orbital_index, &
                record_coefficient_index
        integer :: process_count, process_rank, first_owned_csf_offset, final_csf_offset, initial_block_csf_count
        integer(int64) :: sort_counts(2)
        logical :: unequal_j, cache_exists
        character(48) :: phase
        type(csf_progress_reporter) :: progress
        type(transition_cache_key) :: key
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
            transition_angular_unit, key, cache_exists)
        sort_counts = [0_int64, merge(0_int64, 1_int64, cache_exists)]
        if (cache_exists) then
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
                progress = csf_progress_reporter()
                block
                    use input_error_handling, only: fail_file_io
                    integer :: file_status
                    character(512) :: file_message
                    open(newunit=coefficient_scratch_unit, status="scratch", form="unformatted", action="readwrite", &
                        iostat=file_status, iomsg=file_message)
                    if (file_status /= 0) call fail_file_io("Opening scratch file", file_status, file_message)
                end block
                ! Buffer the orbital-pair contributions above the cutoff for one CSF pair at a time.
                record_coefficient_capacity = 32
                allocate(record_integral_labels(record_coefficient_capacity), stat=storage_status)
                if (storage_status /= 0) error stop "write_transition_angular_coefficients: cannot allocate record_integral_labels"
                allocate(record_angular_coefficients(record_coefficient_capacity), stat=storage_status)
                if (storage_status /= 0) &
                    error stop "write_transition_angular_coefficients: cannot allocate record_angular_coefficients"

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
                                    if (record_coefficient_count > record_coefficient_capacity) then
                                        call grow_angular_record()
                                    end if
                                    record_integral_labels(record_coefficient_count) = orbital_index*orbital_index_radix + &
                                        orbital_index
                                    record_angular_coefficients(record_coefficient_count) = shell_coefficients(orbital_index)
                                end do
                            else
                                if (abs(shell_coefficients(1)) > cutoff) then
                                    record_coefficient_count = record_coefficient_count + 1
                                    if (record_coefficient_count > record_coefficient_capacity) then
                                        call grow_angular_record()
                                    end if
                                    record_integral_labels(record_coefficient_count) = orbital_index*orbital_index_radix + &
                                        ket_orbital_index
                                    record_angular_coefficients(record_coefficient_count) = shell_coefficients(1)
                                end if
                            end if
                        end if
                        if (record_coefficient_count <= 0) cycle
                        ! Store one-based indices relative to each side's current block.
                        write (coefficient_scratch_unit) bra_csf_index - first_initial_csf_index + 1, ket_csf_index - &
                            & first_final_csf_index + 1, record_coefficient_count
                        write (coefficient_scratch_unit) (record_integral_labels(record_coefficient_index), &
                            record_angular_coefficients(record_coefficient_index),record_coefficient_index=1, &
                            record_coefficient_count)
                        sort_counts(1) = sort_counts(1) + record_coefficient_count

                    end do
                end do
                if (allocated(record_integral_labels)) then
                    deallocate(record_integral_labels)
                else
                    write(error_unit,'(a)') "write_transition_angular_coefficients: record_integral_labels is not allocated"
                end if
                if (allocated(record_angular_coefficients)) then
                    deallocate(record_angular_coefficients)
                else
                    write(error_unit,'(a)') "write_transition_angular_coefficients: record_angular_coefficients is not allocated"
                end if
                ! Reorder the block pair's records by packed orbital label for radial contraction.
                call sort_transition_angular_coefficients(coefficient_scratch_unit, transition_angular_unit, &
                    angular_debug_flags(2), &
                    initial_block_index, final_block_index, process_layout=process_layout)
                close(coefficient_scratch_unit)
                first_final_csf_index = final_csf_offset + final_cumulative_csf_counts(final_block_index) + 1
            end do
            first_initial_csf_index = initial_cumulative_csf_counts(initial_block_index) + 1
        end do
        ! Append the cache key after the last block pair, then rewind for contraction.
        write (transition_angular_unit) key
        rewind (transition_angular_unit)
        call report_sorted_coefficients(reduce_angular_counts)

    contains

        subroutine grow_angular_record()
            integer, allocatable :: new_labels(:)
            real(real64), allocatable :: new_coefficients(:)
            integer :: used

            used = record_coefficient_count-1
            allocate(new_labels(2*used), new_coefficients(2*used))
            new_labels(:used) = record_integral_labels(:used)
            new_coefficients(:used) = record_angular_coefficients(:used)
            call move_alloc(new_labels, record_integral_labels)
            call move_alloc(new_coefficients, record_angular_coefficients)
            record_coefficient_capacity = size(record_integral_labels)
        end subroutine grow_angular_record

        subroutine report_sorted_coefficients(reduce_counts)
            procedure(sum_angular_sort_counts), optional :: reduce_counts

            ! A rank reusing its cache still joins the multipole summary with zero new coefficients.
            if (present(reduce_counts)) call reduce_counts(sort_counts)
            if (process_rank > 0) return
            if (sort_counts(2) == 0) return
            if (process_rank == 0 .and. .not. present(reduce_counts)) return
            write (output_unit, "(2a,/,a,i0)") trim(phase), " sorted", "coefficients  = ", sort_counts(1)
            if (process_rank == 0) write (output_unit, "(a,i0,a,i0)") "ranks rebuilt = ", sort_counts(2), "/", process_count
            flush (output_unit)
        end subroutine report_sorted_coefficients
    end subroutine prepare_angular_coefficients

    subroutine read_angular_block(transition_angular_unit, distributed)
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
        logical, intent(in) :: distributed

        ! Local declarations
        integer :: matrix_integral_count, preceding_coefficient_count, initial_block_index, final_block_index, &
            stored_integral_index, packed_integral_label, record_pair_count, record_pair_index
        integer :: process_layout(2)

        matrix_integral_count = 0
        preceding_coefficient_count = 0
        if (distributed) then
            read (transition_angular_unit) initial_block_index, final_block_index, orbital_count, requested_multipole_count, &
                process_layout
        else
            read (transition_angular_unit) initial_block_index, final_block_index, orbital_count, requested_multipole_count
        end if
        read (transition_angular_unit) stored_transition_integral_count
        do stored_integral_index = 1, stored_transition_integral_count
            read (transition_angular_unit) packed_integral_label, record_pair_count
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
            read (transition_angular_unit) (transition_bra_csf_indices(record_pair_index + preceding_coefficient_count), &
                transition_ket_csf_indices(record_pair_index + preceding_coefficient_count), &
                transition_angular_coefficients(record_pair_index + preceding_coefficient_count),record_pair_index=1, &
                    record_pair_count)
            preceding_coefficient_count = preceding_coefficient_count + record_pair_count
        end do

        ! Offsets count preceding coefficients. The final sentinel gives the end of the last group.
        transition_integral_coefficient_offsets(matrix_integral_count+1) = preceding_coefficient_count
        transition_integral_count = matrix_integral_count
    end subroutine read_angular_block
end module transition_angular_generation
