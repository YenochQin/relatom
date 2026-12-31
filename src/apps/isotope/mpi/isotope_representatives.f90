module isotope_representatives
    use isotope_pair_filter, only: occupation_change, screen_isotope_pair
    implicit none (type, external)
    private
    type, public :: representatives
        integer :: groups = 0
        integer, allocatable :: group_of(:), representative(:), counts(:), degrees(:), scratch(:)
    contains
        procedure :: start_links, candidate
    end type
contains
    subroutine start_links(self)
        class(representatives), intent(inout) :: self
        self%degrees = 1
    end subroutine

    logical function candidate(self,left,right,order,change)
        class(representatives), intent(inout) :: self
        integer, intent(in) :: left,right,order
        type(occupation_change), intent(out) :: change
        candidate = screen_isotope_pair(self%representative(left),self%representative(right),order,change)
    end function
end module isotope_representatives
