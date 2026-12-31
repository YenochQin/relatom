module isotope_representatives
    use isotope_pair_filter, only: occupation_change, screen_isotope_pair
    use iso_fortran_env, only: int64
    implicit none (type, external)
    private
    type, public :: representatives
        integer :: groups = 0
        integer, allocatable :: group_of(:), representative(:), counts(:), degrees(:), scratch(:)
        integer :: largest = 0, split_groups = 0
        integer(int64) :: comparisons = 0
    contains
        procedure :: start_links, candidate
    end type
contains
    subroutine start_links(self)
        class(representatives), intent(inout) :: self
        integer :: csf, group
        self%largest = maxval(self%counts(:self%groups))
        ! Each noncontiguous group ends later than its first row + size - 1.
        do csf = 1,size(self%group_of)
            self%scratch(self%group_of(csf)) = csf
        end do
        do group = 1,self%groups
            if (self%scratch(group)-self%representative(group)+1 > self%counts(group)) &
                self%split_groups = self%split_groups+1
        end do

        self%degrees = 1
    end subroutine

    logical function candidate(self,left,right,order,change)
        class(representatives), intent(inout) :: self
        integer, intent(in) :: left,right,order
        type(occupation_change), intent(out) :: change
        self%comparisons = self%comparisons+1
        candidate = screen_isotope_pair(self%representative(left),self%representative(right),order,change)
    end function
end module isotope_representatives
