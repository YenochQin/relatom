module biorthogonal_occupations
    use iso_fortran_env, only: output_unit, real64, int64
    use occupation_factors, only: occupation_table, selected_csf, unselected, occupied_power, &
        prepare => prepare_occupations, apply => apply_occupation_factor
    use biorthogonal_profile, only: profile_enabled, trace_enabled, trace_occupation
    implicit none (type, external)
    private
    public :: occupation_table, selected_csf, prepare_occupations, apply_occupation_factor
contains
    subroutine prepare_occupations(table,side,rank,ranks)
        type(occupation_table), intent(out) :: table
        integer, intent(in) :: side,rank,ranks
        integer(int64) :: start,finish,rate
        if (profile_enabled) call system_clock(start,rate)
        call prepare(table,side,rank,ranks)
        if (profile_enabled) then
            call system_clock(finish)
            write(output_unit,'(a,5(1x,i0),1x,es16.8)') "BIO_TABLE",side,rank,size(table%values,1), &
                size(table%values,2),size(table%values,kind=int64),real(finish-start,real64)/rate
        end if
    end subroutine

    subroutine apply_occupation_factor(input,output,table,block_index,group,shell,diagonal)
        real(real64), intent(in) :: input(:,:), diagonal
        real(real64), intent(out) :: output(size(input,1),size(input,2))
        type(occupation_table), intent(in) :: table
        integer, intent(in) :: block_index, group, shell
        integer :: col, row, local_row, occupation
        call apply(input,output,table,block_index,group,shell,diagonal)
        if (.not.trace_enabled) return
        col = table%column(group,shell)
        local_row = table%offsets(block_index-1)
        do row = table%rank+1,size(input,1),table%ranks
            local_row = local_row+1
            occupation = table%values(local_row,col)
            if (occupation==unselected) cycle
            call trace_occupation(shell,table%first_row(block_index)+row-1,occupation,occupied_power(diagonal,occupation))
        end do
    end subroutine
end module biorthogonal_occupations
