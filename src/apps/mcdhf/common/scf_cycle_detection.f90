! Rank-local, diagnostic-only counterpart of scripts/scf_cycle_screen.py.
module scf_cycle_detection
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)
    private

    integer, parameter :: max_period = 32, capacity = 3*max_period
    real(real64), parameter :: phase_fraction = 0.05_real64

    type, public :: cycle_history
        private
        integer :: count = 0, last = -1
        logical :: reported = .false.
        real(real64) :: tolerance = 0, previous = 0
        real(real64) :: changes(capacity) = 0, floors(capacity) = 0
        real(real64), allocatable :: errors(:,:)
    contains
        procedure :: observe
    end type
contains
    pure logical function repeating(values,period,floor) result(matches)
        real(real64), intent(in) :: values(:),floor
        integer, intent(in) :: period
        real(real64) :: spans(3),limit
        integer :: i

        matches = .false.
        do i=1,3
            associate(part => values((i-1)*period+1:i*period))
                spans(i) = maxval(part)-minval(part)
            end associate
            if (spans(i)<=floor) return
        end do
        if (spans(1)>spans(2) .and. spans(2)>spans(3)) return
        limit = phase_fraction*minval(spans)
        do i=1,period
            associate(phase => values(i::period))
                if (maxval(phase)-minval(phase)>limit) return
            end associate
        end do
        matches = .true.
    end function

    ! Iteration zero seeds the signed EOL difference. A rejected sweep can
    ! seed the next difference but cannot belong to any three-cycle window.
    pure subroutine observe(self,iteration,energy,tolerance,errors,exclude,period,matched)
        class(cycle_history), intent(inout) :: self
        integer, intent(in) :: iteration
        real(real64), intent(in) :: energy,tolerance,errors(:)
        logical, intent(in) :: exclude
        integer, intent(out) :: period
        logical, intent(out) :: matched(size(errors))
        integer :: i,p,n,first
        real(real64) :: previous

        period = 0
        matched = .false.
        if (self%reported) return
        if (.not.ieee_is_finite(energy)) then
            self%last = -1
            self%count = 0
            return
        end if
        previous = self%previous
        self%previous = energy
        if (iteration==0 .or. iteration/=self%last+1 .or. exclude) then
            self%last = iteration
            self%count = 0
            return
        end if
        self%last = iteration
        ! Do not create an overflow in a diagnostic difference, span or threshold.
        if (size(errors)==0 .or. .not.all(ieee_is_finite(errors)) .or. .not.ieee_is_finite(tolerance)) then
            self%count = 0
            return
        end if
        if (max(abs(energy),abs(previous))>huge(energy)/4 .or. tolerance>huge(tolerance)/10 .or. &
            tolerance<=0 .or. any(errors<0)) then
            self%count = 0
            return
        end if
        if (allocated(self%errors)) then
            if (size(self%errors,2)/=size(errors)) then
                deallocate(self%errors)
                self%count = 0
            end if
        end if
        if (.not.allocated(self%errors)) allocate(self%errors(capacity,size(errors)))
        if (abs(tolerance-self%tolerance)>0) self%count = 0
        self%tolerance = tolerance
        if (self%count==capacity) then
            self%changes(:capacity-1) = self%changes(2:)
            self%floors(:capacity-1) = self%floors(2:)
            self%errors(:capacity-1,:) = self%errors(2:,:)
        end if
        n = min(capacity,self%count+1)
        self%count = n
        self%changes(n) = energy-previous
        self%floors(n) = 8*spacing(energy)
        self%errors(n,:) = errors
        do p=2,n/3
            first = n-3*p+1
            if (.not.repeating(self%changes(first:n),p,maxval(self%floors(first:n)))) cycle
            do i=1,size(errors)
                matched(i) = repeating(self%errors(first:n,i),p,10*tolerance)
            end do
            if (any(matched)) then
                period = p
                self%reported = .true.
                return
            end if
        end do
    end subroutine
end module scf_cycle_detection
