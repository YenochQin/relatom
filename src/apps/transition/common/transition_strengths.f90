! Contract the multipole operator with the initial and final states and report transition strengths.
module transition_strengths
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_oscillator_strengths

    abstract interface
        subroutine confirm_selection(selection)
            implicit none (type, external)
            integer, intent(in) :: selection(:)
        end subroutine confirm_selection
    end interface
contains

    ! Prepare all readers together, then contract in first-request order.
    subroutine calculate_oscillator_strengths(report, name, paths, signed_elements, process_layout, &
        reduce_amplitudes, report_directory, reduce_angular_counts, confirm, agree, grant)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit, output_unit
        use calculation_state_files, only: state_files
        use run_report, only: terminal_report
        use biorthogonal_state_files, only: report_cache_output
        use transition_multipoles, only: requests
        use mixing_file_format, only: mixing_file
        use transition_basis_blocks, only: transition_csf_basis_ids
        use transition_basis_blocks, only: block_directory, multipole_run, build_directory, select_blocks, &
            active, forbidden, excluded_by_option
        use calculation_input_defaults, only: input_mixing_file_kind
        use eigenstate_expansions, only: final_shifted_eigenvalues, initial_shifted_eigenvalues, &
            final_csf_mixing_coefficients, initial_csf_mixing_coefficients
        use transition_matrix_workspace, only: transition_coefficient_capacity, &
            transition_angular_coefficients, &
            transition_bra_csf_indices, transition_ket_csf_indices, transition_integral_coefficient_offsets, &
            packed_transition_integral_labels, &
            transition_multipole_rank, transition_multipole_type
        use selected_level_indices, only: final_level_indices, initial_level_indices
        use level_symmetry_metadata, only: final_level_parity_signs, initial_level_parity_signs, final_level_two_j_plus_one, &
            initial_level_two_j_plus_one

        ! Procedure interfaces
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        use map_merged_orbitals_interface, only: map_merged_orbitals
        use transition_angular_generation, only: prepare_angular_coefficients, read_angular_block, sum_angular_sort_counts
        use read_transition_mixing_coefficients_interface, only: open_transition_mixing_pair, read_transition_mixing_coefficients

        use transition_level_pairs, only: process_transition_block, sum_amplitudes
        use transition_line_report, only: open_transition_csv, close_transition_csv, check_transition_csv
        use transition_coordination, only: agree_transition, grant_transition, plan_contraction
        use input_error_handling, only: fail_file_io
        implicit none (type, external)

        ! Arguments
        type(terminal_report), intent(inout) :: report
        character(*), intent(in) :: name(2)
        integer, intent(in), optional :: process_layout(2)
        procedure(sum_amplitudes), optional :: reduce_amplitudes
        procedure(sum_angular_sort_counts), optional :: reduce_angular_counts
        procedure(confirm_selection), optional :: confirm
        procedure(agree_transition), optional :: agree
        procedure(grant_transition), optional :: grant
        character(*), intent(in), optional :: report_directory

        logical, intent(in) :: signed_elements

        ! Local declarations
        type(mixing_file) :: initial_mixing, final_mixing
        type(block_directory) :: blocks
        type(multipole_run), allocatable :: runs(:)
        character(:), allocatable :: csv_path
        type(state_files), intent(in) :: paths(2)
        integer :: k, initial_block_index, final_block_index, status
        logical :: same_initial_and_final_state, report_here

        same_initial_and_final_state = name(1) == name(2)
        report_here = .true.
        if (present(process_layout)) report_here = process_layout(2) == 0
        call open_transition_mixing_pair(initial_mixing,final_mixing,paths,transition_csf_basis_ids, &
            same_initial_and_final_state)
        call build_directory(initial_mixing,final_mixing,blocks)
        allocate(runs(size(requests)),stat=status)
        if (status /= 0) call fail_file_io("Allocate transition runs",status,"Insufficient memory")
        do k = 1,size(requests)
            call select_blocks(requests(k),blocks,runs(k))
        end do
        if (present(confirm)) then
            block
                ! MPI receives one contiguous vector of decisions, independent
                ! of the layout and allocatable members of each multipole run.
                integer :: selected(size(requests))
                selected = runs%selection
                call confirm(selected)
            end block
        end if
        if (report_here) then
            call report_dimensions("initial",initial_mixing)
            call report_dimensions("final",final_mixing)
            do k = 1,size(requests)
                select case (runs(k)%selection)
                case (forbidden)
                    call report_skip(k,"forbidden by parity or J triangle")
                case (excluded_by_option)
                    call report_skip(k,"excluded by the different-J option")
                end select
            end do
        end if
        if (.not.any(runs%selection == active)) then
            call close_inputs()
            return
        end if

        ! All ranks contract their local coefficients. Only rank zero writes the shared CSV.
        if (report_here) call open_transition_csv(name, input_mixing_file_kind == 0, signed_elements, csv_path, report_directory)
        call check_transition_csv(agree)
        call map_merged_orbitals
        call prepare_angular_coefficients(requests,blocks,name,runs,process_layout,reduce_angular_counts,agree,grant)

        call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_angular_coefficients, transition_coefficient_capacity, 1)
        do k = 1,size(requests)
            if (runs(k)%selection /= active) cycle
            ! Rebind even on a cache hit. The allowed table already includes the
            ! operator parity and different-J option. Each angular read uses POS.
            transition_multipole_rank = requests(k)%rank
            transition_multipole_type = merge(0,1,requests(k)%electric)
            call plan_contraction(requests(k)%code,blocks,runs(k),grant)

            ! Independent positional cursors, including for a shared same-state unit.
            initial_mixing%current_block_index = 0
            do initial_block_index = 1,size(blocks%initial)
                call read_transition_mixing_coefficients(initial_mixing,1)
                final_mixing%current_block_index = 0
                do final_block_index = 1,size(blocks%final)
                    call read_transition_mixing_coefficients(final_mixing,2)
                    call read_angular_block(runs(k),blocks%initial(initial_block_index), &
                        blocks%final(final_block_index),process_layout)
                    if (runs(k)%allowed(initial_block_index,final_block_index)) then
                        call process_transition_block(same_initial_and_final_state,report_here,signed_elements,reduce_amplitudes)
                    end if
                    ! Release this final block before advancing its cursor.
                    if (associated(final_shifted_eigenvalues)) then
                        deallocate(final_shifted_eigenvalues)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_shifted_eigenvalues is not allocated"
                    end if
                    if (associated(final_csf_mixing_coefficients)) then
                        deallocate(final_csf_mixing_coefficients)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_csf_mixing_coefficients is not allocated"
                    end if
                    if (associated(final_level_indices)) then
                        deallocate(final_level_indices)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_level_indices is not allocated"
                    end if
                    if (associated(final_level_two_j_plus_one)) then
                        deallocate(final_level_two_j_plus_one)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_level_two_j_plus_one is not allocated"
                    end if
                    if (associated(final_level_parity_signs)) then
                        deallocate(final_level_parity_signs)
                    else
                        write(error_unit,'(a)') "calculate_oscillator_strengths: final_level_parity_signs is not allocated"
                    end if

                end do
                ! Keep the initial block until all final blocks have been processed.
                if (associated(initial_shifted_eigenvalues)) then
                    deallocate(initial_shifted_eigenvalues)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_shifted_eigenvalues is not allocated"
                end if
                if (associated(initial_csf_mixing_coefficients)) then
                    deallocate(initial_csf_mixing_coefficients)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_csf_mixing_coefficients is not allocated"
                end if
                if (associated(initial_level_indices)) then
                    deallocate(initial_level_indices)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_level_indices is not allocated"
                end if
                if (associated(initial_level_two_j_plus_one)) then
                    deallocate(initial_level_two_j_plus_one)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_level_two_j_plus_one is not allocated"
                end if
                if (associated(initial_level_parity_signs)) then
                    deallocate(initial_level_parity_signs)
                else
                    write(error_unit,'(a)') "calculate_oscillator_strengths: initial_level_parity_signs is not allocated"
                end if

            end do
            close(runs(k)%unit,iostat=status)
            call check_transition_csv(agree,status,runs(k)%path)
            runs(k)%unit = -1
            deallocate(runs(k)%angular)
        end do
        call close_inputs()
        if (allocated(packed_transition_integral_labels)) &
            deallocate(packed_transition_integral_labels, transition_integral_coefficient_offsets)
        call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_angular_coefficients, transition_coefficient_capacity, 3)
        call close_transition_csv(report_here,agree)
        if (report_here) then
            call report%output(merge("Phase CSV     ", "Transition CSV", signed_elements), csv_path)
            do k = 1,size(runs)
                if (runs(k)%selection /= active) cycle
                associate (cache => runs(k))
                    if (present(process_layout)) then
                        call report_cache_output(report, "Angular cache", cache%path, cache%written, process_layout(1))
                    else
                        call report_cache_output(report, "Angular cache", cache%path, cache%written)
                    end if
                end associate
            end do
        end if
    contains
        subroutine close_inputs()
            integer :: final_status
            final_status = 0
            if (.not.same_initial_and_final_state) close(final_mixing%unit,iostat=final_status)
            close(initial_mixing%unit,iostat=status)
            if (final_status /= 0) status = final_status
            call check_transition_csv(agree,status,"Mixing stream")
        end subroutine close_inputs

        subroutine report_skip(index, reason)
            integer, intent(in) :: index
            character(*), intent(in) :: reason
            write(output_unit,'(8a)') "Skipping ",requests(index)%name," for ",trim(name(1))," -> ",trim(name(2)),": ",reason
        end subroutine report_skip

        subroutine report_dimensions(side, input)
            character(*), intent(in) :: side
            type(mixing_file), intent(in) :: input
            write(output_unit,'(a,i0)') "  electron_count = ",input%electron_count
            write(output_unit,'(3a,i0)') "  ",side,"_csf_count = ",input%csf_count
            write(output_unit,'(3a,i0)') "  ",side,"_orbital_count = ",input%orbital_count
            write(output_unit,'(3a,i0)') "  ",side,"_transition_block_count = ",input%block_count
        end subroutine report_dimensions
    end subroutine calculate_oscillator_strengths
end module transition_strengths
