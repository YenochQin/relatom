program collector_observed
    use iso_fortran_env, only: real64
    use angular_coefficient_buffer, only: allocate_angular_buffer
    use angular_coefficient_buffer_state, only: angular_buffer_capacity
    use two_electron_output, only: pair_terms, put_coulomb, put_breit
    use breit_angular_coefficient_buffer, only: collect_breit_angular_coefficient
    use collector_checks, only: check_terms
    implicit none (type, external)
    type(pair_terms) :: terms
    integer :: i,n
    call allocate_angular_buffer()
    n = angular_buffer_capacity
    do i=1,n
        call put_coulomb(terms,1,2,3,4,0,9.0_real64,output_rank=1)
        call put_coulomb(terms,1,2,3,4,1,real(i,real64),output_rank=1)
    end do
    if (terms%count /= n .or. angular_buffer_capacity /= n) error stop "Coulomb filter or capacity"
    call put_breit(terms,3,4,3,2,1,-7,-0.5_real64)
    if (terms%count/=n+1) error stop "Breit receiver"
    call collect_breit_angular_coefficient(terms%count,3,4,3,2,1,-7,-0.5_real64)
    if (terms%count/=n+2) error stop "Direct Breit receiver"
    call check_terms(terms%count,n)
end program collector_observed
