module jj2lsj_f_index
    ! Module dependencies
    use iso_fortran_env, only: real64
    use jj2lsj_f_ranges, only: initialize => prepare_f_index, find_f_record, indexes
    use jj2lsj_profile, only: profile_time, profile_emit
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_f_index, find_f_record, f_index_bytes
contains
    subroutine prepare_f_index(occupation)
        ! Arguments
        integer, intent(in) :: occupation

        ! Local declarations
        character(8) :: phase
        real(real64) :: start

        if (occupation<5.or.occupation>7) return
        if (indexes(occupation)%attempted) return
        start = profile_time()
        call initialize(occupation)
        write(phase,"(a,i0,a)") "f",occupation,"_index"
        call profile_emit(phase,start,items=f_index_bytes(occupation))
    end subroutine

    integer function f_index_bytes(occupation) result(bytes)
        ! Arguments
        integer, intent(in) :: occupation

        bytes = 0
        if (occupation < 5 .or. occupation > 7) return
        if (allocated(indexes(occupation)%ranges)) then
            bytes = size(indexes(occupation)%ranges)*(storage_size(indexes(occupation)%ranges)/8)
        end if
    end function f_index_bytes
end module jj2lsj_f_index
