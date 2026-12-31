module collector_checks
    use iso_fortran_env, only: int64,real64
    use angular_coefficient_buffer, only: grow_angular_buffer, release_angular_buffer
    use angular_coefficient_buffer_state, only: labels => angular_coefficient_labels, values => angular_coefficients, &
        angular_buffer_capacity
    implicit none (type, external)
    private
    public :: check_terms
contains
    subroutine check_terms(count,n)
        integer, intent(in) :: count,n
        integer :: i
        if (count < n+1 .or. angular_buffer_capacity /= 2*n) error stop "Breit growth"
        do i=1,n
            if (any(labels(:,i) /= [1,2,3,4,1,0])) error stop "Coulomb label"
            if (transfer(values(i),0_int64) /= transfer(real(i,real64),0_int64)) error stop "Coulomb value"
        end do
        do i=n+1,count
            if (any(labels(:,i) /= [4,3,2,1,3,-7])) error stop "Breit label"
            if (transfer(values(i),0_int64) /= transfer(-0.5_real64,0_int64)) error stop "Breit value"
        end do
        call grow_angular_buffer(retained_terms=0)
        if (angular_buffer_capacity /= 4*n) error stop "Empty cache restore"
        call release_angular_buffer()
    end subroutine
end module collector_checks
