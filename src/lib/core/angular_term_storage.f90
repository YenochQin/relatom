! A term column always has the same six-word representation.
module angular_term_storage
    use iso_fortran_env, only: real64
    use angular_coefficient_buffer_state, only: angular_buffer_capacity, angular_coefficient_labels, angular_coefficients
    use angular_coefficient_buffer, only: grow_angular_buffer
    implicit none (type, external)
    private
    public :: append_term, append_coulomb
contains
    subroutine append_coulomb(count,a,b,c,d,k,value,output_rank)
        integer, intent(inout) :: count
        integer, intent(in) :: a,b,c,d,k
        real(real64), intent(in) :: value
        integer, optional, intent(in) :: output_rank
        if (present(output_rank)) then
            if (k /= output_rank) return
        end if
        call append_term(count,[a,b,c,d,k,0],value)
    end subroutine

    subroutine append_term(count,labels,value)
        integer, intent(inout) :: count
        integer, intent(in) :: labels(6)
        real(real64), intent(in) :: value
        if (count == angular_buffer_capacity) call grow_angular_buffer()
        count = count+1
        angular_coefficient_labels(:,count) = labels
        angular_coefficients(count) = value
    end subroutine
end module angular_term_storage
