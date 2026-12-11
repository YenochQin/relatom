! Set up the corresponding initial and final subshells for the biorthogonal transformation.
module prepare_biorthogonal_subshells_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_biorthogonal_subshells
contains

    subroutine prepare_biorthogonal_subshells(global_trace_level, initial_core_subshell_count, final_core_subshell_count)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use input_error_handling, only: fail_input_io
        use grasp_parameters,   only: max_orbitals
        use biorthogonal_orbital_sets,         only: initial_orbital_count, initial_orbital_kappa, &
            initial_orbital_principal_n, final_orbital_count, final_orbital_kappa, final_orbital_principal_n
        use biorthogonal_subshell_layout,         only: max_biorthogonal_kappa_groups, initial_core_counts_by_group, &
            final_core_counts_by_group, initial_orbital_counts_by_group, final_orbital_counts_by_group, kappa_by_group, &
            initial_kappa_group_by_orbital, final_kappa_group_by_orbital, initial_orbitals_by_group, final_orbitals_by_group, &
            initial_orbital_positions_by_group, final_orbital_positions_by_group, kappa_group_count
        use biorthogonal_orbital_order, only: final_orbital_order_code, initial_orbital_order_code
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: global_trace_level
        integer, intent(in) :: initial_core_subshell_count
        integer, intent(in) :: final_core_subshell_count

        ! Local declarations
        integer :: sorted_kappas(2*max_orbitals)
        integer :: local_trace_level, trace_level, kappa_group_index, orbital_index, combined_orbital_index, &
            & orbital_kappa_value, previous_principal_n
        integer :: insertion_index
        integer :: sorted_kappa_index
        integer :: orbital_position_in_group
        logical :: insertion_position_found

        local_trace_level = 0
        trace_level = max0(local_trace_level,global_trace_level)

        sorted_kappas(:2*max_orbitals) = 100

        kappa_by_group(:max_biorthogonal_kappa_groups) = 0
        initial_orbital_counts_by_group(:max_biorthogonal_kappa_groups) = 0
        final_orbital_counts_by_group(:max_biorthogonal_kappa_groups) = 0
        initial_core_counts_by_group(:max_biorthogonal_kappa_groups) = 0
        final_core_counts_by_group(:max_biorthogonal_kappa_groups) = 0

        initial_kappa_group_by_orbital(:max_orbitals) = 0
        final_kappa_group_by_orbital(:max_orbitals) = 0

        initial_orbitals_by_group(:max_biorthogonal_kappa_groups,:max_biorthogonal_kappa_groups) = 0
        final_orbitals_by_group(:max_biorthogonal_kappa_groups,:max_biorthogonal_kappa_groups) = 0

        initial_orbital_positions_by_group(:max_biorthogonal_kappa_groups,:max_orbitals) = 0
        final_orbital_positions_by_group(:max_biorthogonal_kappa_groups,:max_orbitals) = 0
        ! Sort the kappa quantum numbers
        do combined_orbital_index = 1, initial_orbital_count + final_orbital_count
            if (combined_orbital_index <= initial_orbital_count) then
                orbital_kappa_value = initial_orbital_kappa(combined_orbital_index)
            else
                orbital_kappa_value = final_orbital_kappa(combined_orbital_index-initial_orbital_count)
            end if
            insertion_index = combined_orbital_index - 1
            insertion_position_found = .false.
            do while (insertion_index>0 .and. .not.insertion_position_found)
                if (orbital_kappa_value <= sorted_kappas(insertion_index)) then
                    sorted_kappas(insertion_index+1) = sorted_kappas(insertion_index)
                    insertion_index = insertion_index - 1
                else
                    insertion_position_found = .true.
                end if
            end do
            sorted_kappas(insertion_index+1) = orbital_kappa_value
        end do
        ! Build the list of distinct kappa values across both orbital sets.
        kappa_group_count = 1
        kappa_by_group(1) = sorted_kappas(1)
        do sorted_kappa_index = 1, 2*max_orbitals - 1
            if (sorted_kappas(sorted_kappa_index)==sorted_kappas(sorted_kappa_index+1) .or. &
                & sorted_kappas(sorted_kappa_index+1)>=100) cycle
            kappa_group_count = kappa_group_count + 1
            kappa_by_group(kappa_group_count) = sorted_kappas(sorted_kappa_index+1)
        end do
        ! Map each state's orbitals to the common kappa groups for angular coefficient storage.
        if (trace_level >= 10) then
            write (output_unit, *) "******************"
            write (output_unit, *) " Grouping orbitals by kappa"
            write (output_unit, *) "******************"
            write (output_unit, *)
            write (output_unit, *) "There are", initial_orbital_count, "orbitals in the initial state"
            write (output_unit, *) "with the following n and kappa quantum numbers"
        end if

        do orbital_index = 1, initial_orbital_count
            if (trace_level >= 10) write (output_unit, *) "orbital number", orbital_index, "n and kappa", &
                initial_orbital_principal_n&
                (orbital_index), initial_orbital_kappa(orbital_index)
            if (orbital_index <= initial_core_subshell_count) then
                do kappa_group_index = 1, kappa_group_count
                    if (kappa_by_group(kappa_group_index) /= initial_orbital_kappa(orbital_index)) cycle
                    initial_kappa_group_by_orbital(orbital_index) = kappa_group_index
                    initial_core_counts_by_group(kappa_group_index) = initial_core_counts_by_group(kappa_group_index) + 1
                    initial_orbital_counts_by_group(kappa_group_index) = initial_orbital_counts_by_group(kappa_group_index) + 1
                    initial_orbitals_by_group(kappa_group_index,initial_orbital_counts_by_group(kappa_group_index)) = orbital_index
                    initial_orbital_positions_by_group(kappa_group_index,orbital_index) = &
                        & initial_orbital_counts_by_group(kappa_group_index)
                end do
            else
                do kappa_group_index = 1, kappa_group_count
                    if (kappa_by_group(kappa_group_index) /= initial_orbital_kappa(orbital_index)) cycle
                    initial_kappa_group_by_orbital(orbital_index) = kappa_group_index
                    initial_orbital_counts_by_group(kappa_group_index) = initial_orbital_counts_by_group(kappa_group_index) + 1
                    initial_orbitals_by_group(kappa_group_index,initial_orbital_counts_by_group(kappa_group_index)) = orbital_index
                    initial_orbital_positions_by_group(kappa_group_index,orbital_index) = &
                        & initial_orbital_counts_by_group(kappa_group_index)
                end do
            end if
        end do

        if (trace_level >= 10) then
            write (output_unit, *) "There are", final_orbital_count, "orbitals in the final state"
            write (output_unit, *) "with the following n and kappa quantum numbers"
        end if
        do orbital_index = 1, final_orbital_count
            if (trace_level >= 10) write (output_unit, *) "orbital number", orbital_index, "n and kappa=", &
                final_orbital_principal_n(orbital_index), final_orbital_kappa(orbital_index)
            if (orbital_index <= final_core_subshell_count) then
                do kappa_group_index = 1, kappa_group_count
                    if (kappa_by_group(kappa_group_index) /= final_orbital_kappa(orbital_index)) cycle
                    final_kappa_group_by_orbital(orbital_index) = kappa_group_index
                    final_core_counts_by_group(kappa_group_index) = final_core_counts_by_group(kappa_group_index) + 1
                    final_orbital_counts_by_group(kappa_group_index) = final_orbital_counts_by_group(kappa_group_index) + 1
                    final_orbitals_by_group(kappa_group_index,final_orbital_counts_by_group(kappa_group_index)) = orbital_index
                    final_orbital_positions_by_group(kappa_group_index,orbital_index) = &
                        & final_orbital_counts_by_group(kappa_group_index)
                end do
            else
                do kappa_group_index = 1, kappa_group_count
                    if (kappa_by_group(kappa_group_index) /= final_orbital_kappa(orbital_index)) cycle
                    final_kappa_group_by_orbital(orbital_index) = kappa_group_index
                    final_orbital_counts_by_group(kappa_group_index) = final_orbital_counts_by_group(kappa_group_index) + 1
                    final_orbitals_by_group(kappa_group_index,final_orbital_counts_by_group(kappa_group_index)) = orbital_index
                    final_orbital_positions_by_group(kappa_group_index,orbital_index) = &
                        & final_orbital_counts_by_group(kappa_group_index)
                end do
            end if
        end do

        if (trace_level >= 10) then
            write (output_unit, *) "Total number of different kappa", kappa_group_count
            do kappa_group_index = 1, kappa_group_count
                write (output_unit, *) "kappa_group_index = ", kappa_group_index, " has kappa = ", kappa_by_group(kappa_group_index)
                write (output_unit, *) "Initial orbitals with this kappa = ", initial_orbital_counts_by_group(kappa_group_index)
                write (output_unit, *) "Final orbitals with this kappa = ", final_orbital_counts_by_group(kappa_group_index)
            end do
            do kappa_group_index = 1, kappa_group_count
                write (output_unit, *) "Position in initial state list"
                do orbital_position_in_group = 1, initial_orbital_counts_by_group(kappa_group_index)
                    write (output_unit, *) "kappa_group_index = ", kappa_group_index, &
                        " orbital_position_in_group = ", orbital_position_in_group, ", orbital index = ", &
                        & initial_orbitals_by_group(kappa_group_index,orbital_position_in_group)
                end do
                write (output_unit, *) "Position in final   state list"
                do orbital_position_in_group = 1, final_orbital_counts_by_group(kappa_group_index)
                    write (output_unit, *) "kappa_group_index = ", kappa_group_index, &
                        " orbital_position_in_group = ", orbital_position_in_group, ", orbital index = ", &
                        & final_orbitals_by_group(kappa_group_index,orbital_position_in_group)
                end do
                write (output_unit, *) "Relative positions for initial state orbitals"
                do orbital_index = 1, initial_orbital_count
                    if (initial_orbital_positions_by_group(kappa_group_index,orbital_index) == 0) cycle
                    write (output_unit, *) "Orbital", orbital_index, " has position ", &
                        initial_orbital_positions_by_group(kappa_group_index, &
                        & orbital_index), "with kappa"&
                        , kappa_by_group(kappa_group_index)
                end do
                write (output_unit, *) "Relative positions for final state orbitals"
                do orbital_index = 1, final_orbital_count
                    if (final_orbital_positions_by_group(kappa_group_index,orbital_index) == 0) cycle
                    write (output_unit, *) "Orbital", orbital_index, " has position ", &
                        final_orbital_positions_by_group(kappa_group_index, &
                        & orbital_index), "with kappa"&
                        , kappa_by_group(kappa_group_index)
                end do
            end do

        end if
        ! Check for increasing principal quantum numbers among the active orbitals of each kappa.
        initial_orbital_order_code = 0
        do kappa_group_index = 1, kappa_group_count
            previous_principal_n = 0
            do orbital_position_in_group = 1 + initial_core_counts_by_group(kappa_group_index), &
                & initial_orbital_counts_by_group(kappa_group_index)
                if (initial_orbital_principal_n(initial_orbitals_by_group(kappa_group_index, &
                    & orbital_position_in_group)) < previous_principal_n) initial_orbital_order_code = 1
                previous_principal_n = initial_orbital_principal_n(initial_orbitals_by_group(kappa_group_index, &
                    & orbital_position_in_group))
            end do
        end do

        final_orbital_order_code = 0
        do kappa_group_index = 1, kappa_group_count
            previous_principal_n = 0
            do orbital_position_in_group = 1 + final_core_counts_by_group(kappa_group_index), &
                & final_orbital_counts_by_group(kappa_group_index)
                if (final_orbital_principal_n(final_orbitals_by_group(kappa_group_index, &
                    & orbital_position_in_group)) < previous_principal_n) final_orbital_order_code = 1
                previous_principal_n = final_orbital_principal_n(final_orbitals_by_group(kappa_group_index, &
                    & orbital_position_in_group))
            end do
        end do

        if (initial_orbital_order_code /= final_orbital_order_code) then
            call fail_input_io(0, -1, "Initial and final orbital order must match")
        end if
        ! For reversed orbital order, check for decreasing principal quantum numbers.
        if (initial_orbital_order_code == 1) then
            do kappa_group_index = 1, kappa_group_count
                previous_principal_n = 0
                do orbital_position_in_group = initial_orbital_counts_by_group(kappa_group_index), &
                    & 1 + initial_core_counts_by_group(kappa_group_index), -1
                    if (initial_orbital_principal_n(initial_orbitals_by_group(kappa_group_index, &
                        & orbital_position_in_group)) < previous_principal_n) initial_orbital_order_code = 2
                    previous_principal_n = initial_orbital_principal_n(initial_orbitals_by_group(kappa_group_index, &
                        & orbital_position_in_group))
                end do
            end do

            do kappa_group_index = 1, kappa_group_count
                previous_principal_n = 0
                do orbital_position_in_group = final_orbital_counts_by_group(kappa_group_index), &
                    & 1 + final_core_counts_by_group(kappa_group_index), -1
                    if (final_orbital_principal_n(final_orbitals_by_group(kappa_group_index, &
                        & orbital_position_in_group)) < previous_principal_n) final_orbital_order_code = 2
                    previous_principal_n = final_orbital_principal_n(final_orbitals_by_group(kappa_group_index, &
                        & orbital_position_in_group))
                end do
            end do
        end if

        if (initial_orbital_order_code==2 .or. final_orbital_order_code==2) then
            call fail_input_io(0, -1, "Orbital order is neither normal nor reversed")
        end if

        if (initial_orbital_order_code == 0) then
            write (output_unit, *) " Normal orbital ordering"
        else
            write (output_unit, *) " Reverse orbital ordering"
        end if

        write (output_unit, *) "*****************"
        write (output_unit, *) " Finished grouping orbitals by kappa"
        write (output_unit, *) "*****************"
        write (output_unit, *)

        return
    end subroutine prepare_biorthogonal_subshells
end module prepare_biorthogonal_subshells_interface
