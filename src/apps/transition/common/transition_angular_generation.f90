module transition_angular_generation
    use, intrinsic :: iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer, require_stream
    use transition_pair_staging, only: transition_batch_capacity
    use input_error_handling, only: fail_file_io
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_angular_coefficients, read_angular_block, sum_angular_sort_counts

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
    subroutine prepare_angular_coefficients(op, blocks, name, run, process_layout, reduce_angular_counts)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use csf_progress, only: csf_progress_reporter
        use grasp_parameters,   only: orbital_index_radix, max_orbitals
        use transition_basis_blocks, only: block_directory, multipole_run
        use transition_multipoles, only: multipole
        use debug_output_settings,         only: angular_debug_flags
        use orbital_csf_basis, only: orbital_count
        ! Procedure interfaces
        use transition_angular_cache, only: open_cache, finish_cache
        use calculation_input_defaults, only: angular_output_dump_flag
        use biorthogonal_state_files, only: report_cache_hits

        use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients

        ! Procedure interfaces
        use sort_transition_angular_coefficients_interface, only: transition_block_counts, begin_transition_block, &
            emit_transition_pair, sort_transition_angular_coefficients
        implicit none (type, external)

        ! Arguments
        type(multipole), intent(in) :: op
        type(block_directory), intent(in) :: blocks
        type(multipole_run), intent(inout) :: run
        character(*), intent(in) :: name(2)
        integer, intent(in), optional :: process_layout(2)
        procedure(sum_angular_sort_counts), optional :: reduce_angular_counts

        ! Local constants
        real(real64), parameter :: cutoff = 1.0e-10_real64

        ! Local declarations
        integer :: storage_status
        integer :: coefficient_scratch_unit, batch_capacity
        type(stream_writer) :: output, scratch
        type(transition_block_counts) :: counts
        integer :: initial_block_index, final_block_index
        integer :: process_count, process_rank, pair_index, last_pair
        character(48) :: phase
        process_count = 1
        process_rank = -1
        if (present(process_layout)) then
            process_count = process_layout(1)
            process_rank = process_layout(2)
        end if
        phase = "Transition "//op%name//" angular coefficients"
        call open_cache(name,op,process_count,process_rank,run%unit,run%local_hit,output,run%path)
        ! One reduction per multipole, even if only workers had a cache miss.
        last_pair = 1 + size(blocks%initial) * size(blocks%final)
        allocate(run%counts(last_pair + process_count), source=0_int64)
        run%counts(1) = merge(0_int64, 1_int64, run%local_hit)
        if (run%local_hit) then
            run%counts(last_pair+1+max(0,process_rank)) = 1
            call report_sorted_coefficients(reduce_angular_counts)
            return
        end if
        batch_capacity = transition_batch_capacity()
        do initial_block_index = 1,size(blocks%initial)
            do final_block_index = 1,size(blocks%final)
                pair_index = 1 + (initial_block_index-1)*size(blocks%final) + final_block_index
                call begin_transition_block(counts,output,batch_capacity)
                ! Forbidden pairs still occupy their ordered empty block in TRN--ANG.
                if (run%allowed(initial_block_index,final_block_index)) call generate_block()
                coefficient_scratch_unit = -1
                if (scratch%handle() /= -1) then
                    call scratch%release_unit(coefficient_scratch_unit)
                    call check_scratch()
                end if
                call sort_transition_angular_coefficients(counts,coefficient_scratch_unit,output,run%counts(pair_index), &
                    angular_debug_flags(2),initial_block_index,final_block_index,process_layout)
                if (coefficient_scratch_unit /= -1) then
                    close(coefficient_scratch_unit,iostat=storage_status)
                    if (storage_status /= 0) call output%fail("Close transition scratch","Close failed",storage_status)
                end if
                call require_stream(output)
            end do
        end do
        call finish_cache(output,run%unit)
        call report_sorted_coefficients(reduce_angular_counts)

    contains

        subroutine generate_block()
            type(csf_progress_reporter) :: progress
            integer :: bra_csf_index, ket_csf_index, record_coefficient_count, orbital_index, ket_orbital_index
            integer, allocatable :: record_integral_labels(:)
            real(real64), allocatable :: record_angular_coefficients(:)
            real(real64) :: shell_coefficients(max_orbitals)

            associate (bra => blocks%initial(initial_block_index), ket => blocks%final(final_block_index))
                ! Buffer the orbital-pair contributions above the cutoff for one CSF pair at a time.
                allocate(record_integral_labels(orbital_count),record_angular_coefficients(orbital_count),stat=storage_status)
                if (storage_status /= 0) call allocation_error()

                do bra_csf_index = bra%first + max(0,process_rank),bra%last, process_count
                    if (process_rank <= 0) call progress%report(phase, initial_block_index, &
                        bra_csf_index - bra%first + 1, bra%csfs, &
                        distributed=present(process_layout), final_block_index=final_block_index)
                    do ket_csf_index = ket%first, ket%last
                        record_coefficient_count = 0

                        call calculate_one_electron_tensor_coefficients(op%rank,op%parity, &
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
                        call emit_transition_pair(counts,scratch,bra_csf_index-bra%first+1, &
                            ket_csf_index-ket%first+1,record_integral_labels(:record_coefficient_count), &
                            record_angular_coefficients(:record_coefficient_count))
                        call check_scratch()

                    end do
                end do
                deallocate(record_integral_labels,record_angular_coefficients)
            end associate
        end subroutine generate_block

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
            if (present(reduce_counts)) call reduce_counts(run%counts)
            if (process_rank > 0) return
            call report_cache_hits(run%path, run%counts(last_pair+1:))
            if (run%counts(1) == 0) return
            if (process_rank == 0 .and. .not. present(reduce_counts)) return
            if (angular_output_dump_flag == 1) run%written = int(run%counts(1))
            write (output_unit, "(2a,/,a,i0)") trim(phase), " sorted", "coefficients  = ", sum(run%counts(2:last_pair))
            if (process_rank == 0) write (output_unit, "(a,i0,a,i0)") "ranks rebuilt = ", run%counts(1), "/", process_count
            slot = 1
            do initial = 1, size(blocks%initial)
                do final = 1, size(blocks%final)
                    slot = slot + 1
                    write(output_unit, "(a,i0,a,i0,a,i0)") "  Blocks ", initial, " -> ", final, &
                        "  coefficients = ", run%counts(slot)
                end do
            end do
            flush (output_unit)
        end subroutine report_sorted_coefficients
    end subroutine prepare_angular_coefficients

    subroutine read_angular_block(transition_angular_unit, initial_block, final_block, process_layout)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use grasp_parameters, only: orbital_index_radix
        use transition_basis_blocks, only: transition_block
        ! Module dependencies
        use orbital_csf_basis, only: orbital_count
        use transition_angular_cache, only: check_transition_allocation
        use map_merged_orbitals_interface, only: valid_transition_orbitals
        use transition_matrix_workspace, only: reserve_transition_groups, &
            transition_coefficient_capacity, transition_angular_coefficients, transition_bra_csf_indices, &
            transition_ket_csf_indices, transition_integral_count, &
            transition_integral_coefficient_offsets, packed_transition_integral_labels, requested_multipole_count

        ! Procedure interfaces
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: transition_angular_unit
        type(transition_block), intent(in) :: initial_block, final_block
        integer, optional, intent(in) :: process_layout(2)

        ! Local declarations
        integer :: preceding_coefficient_count, status, header(4), layout(2), stored_integral_index, &
            packed_integral_label, record_pair_count, record_pair_index, nbra, nket, group_count
        preceding_coefficient_count = 0
        nbra = initial_block%csfs
        nket = final_block%csfs
        read(transition_angular_unit,iostat=status) header
        if (status /= 0) call fail_file_io("Read TRN--ANG block",status,"Truncated header")
        if (any(header /= [initial_block%index,final_block%index,orbital_count,requested_multipole_count])) &
            call fail_file_io("Read TRN--ANG block",1,"Unexpected block identity")
        if (present(process_layout)) then
            read(transition_angular_unit,iostat=status) layout
            if (status /= 0) call fail_file_io("Read TRN--ANG layout",status,"Truncated rank layout")
            if (any(layout /= process_layout)) call fail_file_io("Read TRN--ANG layout",1,"Unexpected rank")
        end if
        read(transition_angular_unit,iostat=status) group_count
        if (status /= 0) call fail_file_io("Read TRN--ANG groups",status,"Missing group count")
        if (group_count < 0 .or. group_count > orbital_count**2) &
            call fail_file_io("Read TRN--ANG groups",1,"Invalid group count")
        call reserve_transition_groups(group_count,status)
        call check_transition_allocation(status)
        do stored_integral_index = 1, group_count
            read(transition_angular_unit,iostat=status) packed_integral_label, record_pair_count
            if (status /= 0) call fail_file_io("Read TRN--ANG group",status,"Truncated group")
            if (record_pair_count < 1 .or. record_pair_count > huge(0)-preceding_coefficient_count .or. &
                record_pair_count > int(nbra,int64)*nket) call fail_file_io("Read TRN--ANG group",1,"Invalid count")
            if (.not.valid_transition_orbitals(packed_integral_label/orbital_index_radix, &
                mod(packed_integral_label,orbital_index_radix))) &
                call fail_file_io("Read TRN--ANG group",1,"Invalid orbital label, mapping or radial endpoint")
            packed_transition_integral_labels(stored_integral_index) = packed_integral_label
            ! Read configuration pairs and coefficients for this integral
            do while (record_pair_count + preceding_coefficient_count > transition_coefficient_capacity)
                call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
                    transition_angular_coefficients, transition_coefficient_capacity, 2, populated=preceding_coefficient_count)
            end do
            transition_integral_coefficient_offsets(stored_integral_index) = preceding_coefficient_count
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
        transition_integral_coefficient_offsets(group_count+1) = preceding_coefficient_count
        transition_integral_count = group_count
    end subroutine read_angular_block
end module transition_angular_generation
