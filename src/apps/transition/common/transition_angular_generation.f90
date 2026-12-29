module transition_angular_generation
    use, intrinsic :: iso_fortran_env, only: int64
    use binary_stream_writer, only: stream_writer, require_stream
    use transition_angular_cache, only: read_angular_block, cutoff, open_cache, finish_cache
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
        call open_cache(name,op,blocks,process_count,process_rank,run,output)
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
                associate (entry => run%angular(initial_block_index,final_block_index))
                    entry%first = output%tell()
                    call sort_transition_angular_coefficients(counts,coefficient_scratch_unit,output,run%counts(pair_index), &
                        angular_debug_flags(2),initial_block_index,final_block_index,entry%groups)
                    entry%terms = int(run%counts(pair_index))
                    entry%after = output%tell()
                end associate
                if (coefficient_scratch_unit /= -1) then
                    close(coefficient_scratch_unit,iostat=storage_status)
                    if (storage_status /= 0) call output%fail("Close transition scratch","Close failed",storage_status)
                end if
                call require_stream(output)
            end do
        end do
        call finish_cache(output,run%unit,op,blocks,process_count,process_rank)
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

end module transition_angular_generation
