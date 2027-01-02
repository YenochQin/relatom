! Rank-local measurements only. Do not insert collectives inside unequal block loops.
module transition_group_output
    use iso_fortran_env, only: int64, error_unit
    use transition_group_records, only: append_group, block_work, check_generation
    use transition_basis_blocks, only: transition_block, multipole_run
    use transition_multipoles, only: multipole
    implicit none (type, external)
    private
    public :: append_group, block_work, finish_generation
    logical, parameter, public :: measure_sort = .true.
contains
    subroutine finish_generation(work,rank,ranks,bra,ket,selected,ops,runs)
        type(block_work), intent(in) :: work
        integer, intent(in) :: rank,ranks,selected(:)
        type(transition_block), intent(in) :: bra,ket
        type(multipole), intent(in) :: ops(:)
        type(multipole_run), intent(in) :: runs(:)
        integer(int64) :: rate
        integer :: j,k
        character(8) :: flag

        call check_generation(work,rank,ranks,bra,ket,selected,ops,runs)
        call get_environment_variable("RELATOM_TRANSITION_WORK",flag)
        if (flag /= "1") return
        call system_clock(count_rate=rate)
        write(error_unit,'(*(g0))') "transition block rank=",rank," i=",bra%index," f=",ket%index, &
            " visited=",work%visited," prepared=",work%prepared," types=",size(selected)
        do j = 1,size(selected)
            k = selected(j)
            write(error_unit,'(*(g0))') "transition tensor rank=",rank," i=",bra%index," f=",ket%index, &
                " type=",ops(k)%name," evaluations=",work%prepared," terms=",runs(k)%angular(bra%index,ket%index)%terms, &
                " sort_ticks=",work%sort_ticks(j)," ticks_per_second=",rate
        end do
    end subroutine finish_generation
end module transition_group_output
