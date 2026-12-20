module biorthogonal_occupations
    use iso_fortran_env, only: real64, int8, int64, output_unit
    use csf_quantum_queries, only: csf_occupation, csf_total_j_code
    use orbital_csf_basis, only: csf_count, orbital_count, orbital_kappa
    use transition_basis_blocks, only: cumulative_csf_counts, transition_block_count
    use biorthogonal_subshell_layout, only: kappa_by_group, kappa_group_count, max_biorthogonal_kappa_groups, &
        initial_orbitals_by_group, final_orbitals_by_group, initial_core_counts_by_group, final_core_counts_by_group, &
        initial_orbital_counts_by_group, final_orbital_counts_by_group
    use biorthogonal_transition_selection, only: restrict_j_symmetries_flag, selected_initial_two_j_plus_one, &
        selected_final_two_j_plus_one, selected_initial_j_count, selected_final_j_count
    use biorthogonal_profile, only: profile_enabled, trace_enabled, trace_occupation
    implicit none (type, external)
    private
    public :: selected_csf, prepare_occupations, apply_occupation_factor

    integer(int8), parameter :: unselected = -1_int8
    type, public :: occupation_table
        private
        integer :: rank, ranks
        integer :: column(max_biorthogonal_kappa_groups,max_biorthogonal_kappa_groups)
        integer, allocatable :: first_row(:), offsets(:)
        integer(int8), allocatable :: values(:,:)
    end type
contains
    logical function selected_csf(side, row)
        integer, intent(in) :: side, row
        integer :: j_code

        selected_csf = .true.
        if (restrict_j_symmetries_flag == 0) return
        j_code = csf_total_j_code(row)
        if (side == 1) then
            selected_csf = any(selected_initial_two_j_plus_one(:selected_initial_j_count) == j_code)
        else
            selected_csf = any(selected_final_two_j_plus_one(:selected_final_j_count) == j_code)
        end if
    end function

    ! Copy only active orbitals and locally owned rows before releasing the descriptor.
    subroutine prepare_occupations(table, side, rank, ranks)
        type(occupation_table), intent(out) :: table
        integer, intent(in) :: side, rank, ranks
        integer :: orbitals(orbital_count), capacities(orbital_count)
        integer :: group, shell, core, total, orbital, columns, block_index, rows, first, last
        integer :: row, local_row, col, occupation
        integer(int64) :: start, finish, rate

        if (profile_enabled) call system_clock(start,rate)
        table%rank = rank
        table%ranks = ranks
        table%column = 0
        columns = 0
        do group = 1,kappa_group_count
            if (side == 1) then
                core = initial_core_counts_by_group(group)
                total = initial_orbital_counts_by_group(group)
            else
                core = final_core_counts_by_group(group)
                total = final_orbital_counts_by_group(group)
            end if
            do shell = core+1,total
                if (side == 1) then
                    orbital = initial_orbitals_by_group(group,shell)
                else
                    orbital = final_orbitals_by_group(group,shell)
                end if
                if (orbital < 1 .or. orbital > orbital_count) error stop "Invalid biorthogonal orbital index"
                if (orbital_kappa(orbital) /= kappa_by_group(group)) error stop "Inconsistent biorthogonal kappa mapping"
                columns = columns + 1
                if (columns > orbital_count) error stop "Too many active biorthogonal orbitals"
                table%column(group,shell) = columns
                orbitals(columns) = orbital
                capacities(columns) = 2*abs(orbital_kappa(orbital))
                if (capacities(columns) > huge(0_int8)) error stop "CSF occupation exceeds descriptor width"
            end do
        end do

        ! Each block restarts the generator's cyclic bra assignment at rank zero.
        allocate(table%first_row(transition_block_count),table%offsets(0:transition_block_count))
        table%offsets(0) = 0
        first = 1
        do block_index = 1,transition_block_count
            last = cumulative_csf_counts(block_index)
            if (last < first .or. last > csf_count) error stop "Invalid biorthogonal CSF block"
            table%first_row(block_index) = first
            rows = max(0,last-first+1-rank)
            table%offsets(block_index) = table%offsets(block_index-1) + rows/ranks + min(1,mod(rows,ranks))
            first = last+1
        end do
        if (first-1 /= csf_count) error stop "Incomplete biorthogonal CSF blocks"
        allocate(table%values(table%offsets(transition_block_count),columns))
        local_row = 0
        do block_index = 1,transition_block_count
            do row = table%first_row(block_index)+rank,cumulative_csf_counts(block_index),ranks
                local_row = local_row+1
                if (.not.selected_csf(side,row)) then
                    table%values(local_row,:) = unselected
                    cycle
                end if
                do col = 1,columns
                    occupation = csf_occupation(orbitals(col),row)
                    if (occupation < 0 .or. occupation > capacities(col)) error stop "Invalid CSF subshell occupation"
                    table%values(local_row,col) = int(occupation,int8)
                end do
            end do
        end do
        if (profile_enabled) then
            call system_clock(finish)
            write(output_unit,'(a,5(1x,i0),1x,es16.8)') "BIO_TABLE", side, rank, local_row, columns, &
                size(table%values,kind=int64), real(finish-start,real64)/rate
        end if
    end subroutine

    subroutine apply_occupation_factor(input, output, table, block_index, group, shell, diagonal)
        real(real64), intent(in) :: input(:,:), diagonal
        real(real64), intent(out) :: output(size(input,1),size(input,2))
        type(occupation_table), intent(in) :: table
        integer, intent(in) :: block_index, group, shell
        integer :: col, row, local_row, occupation
        real(real64) :: factor

        col = table%column(group,shell)
        if (col == 0) error stop "No occupation column for active subshell"
        output = 0.0_real64
        local_row = table%offsets(block_index-1)
        do row = table%rank+1,size(input,1),table%ranks
            local_row = local_row+1
            occupation = table%values(local_row,col)
            if (occupation == unselected) then
                output(row,:) = input(row,:)
                cycle
            end if
            factor = 1.0_real64
            if (occupation > 0) factor = diagonal**occupation
            output(row,:) = factor*input(row,:)
            if (trace_enabled) call trace_occupation(shell,table%first_row(block_index)+row-1,occupation,factor)
        end do
    end subroutine
end module biorthogonal_occupations
