! Check the complete legacy entry points and the new pair receiver independently.
program collector_observed
    use iso_fortran_env, only: real64
    use angular_coefficient_buffer, only: allocate_angular_buffer
    use angular_coefficient_buffer_state, only: count => angular_coefficient_count, angular_buffer_capacity
    use two_electron_output, only: pair_terms, put_coulomb, put_breit
    use collector_checks, only: check_terms
    use mcp_coefficient_output, only: buffer_mcp_coefficient
    use breit_angular_coefficient_buffer, only: collect_breit_angular_coefficient
    use debug_output_settings, only: angular_debug_unit, angular_coefficient_debug_flag
    use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
    implicit none (type, external)
    integer :: i, n
    integer :: bra, ket, status
    type(pair_terms) :: terms
    open(newunit=angular_debug_unit,status="scratch",action="readwrite",form="formatted")
    orbital_principal_n(1:4) = [1,2,3,4]
    orbital_symmetry_labels(1:4) = "s"
    angular_coefficient_debug_flag = 1
    call allocate_angular_buffer()
    count = 0
    n = angular_buffer_capacity
    terms=pair_terms(1,17,9)
    do i=1,n
        call buffer_mcp_coefficient(17,9,1,2,3,4,0,9.0_real64,output_rank=1)
        if (i==1) then
            call buffer_mcp_coefficient(17,9,1,2,3,4,1,real(i,real64),output_rank=1)
        else
            call put_coulomb(terms,1,2,3,4,1,real(i,real64),output_rank=1)
        end if
    end do
    if (count /= n .or. angular_buffer_capacity /= n) error stop "Coulomb filter or capacity"
    terms=pair_terms(2,19,8)
    call put_breit(terms,3,4,3,2,1,-7,-0.5_real64)
    if (count/=n+1) error stop "Full Breit receiver"
    call collect_breit_angular_coefficient(21,7,3,4,3,2,1,-7,-0.5_real64)
    if (count/=n+2) error stop "Full Breit interface"
    rewind(angular_debug_unit)
    do i=1,n
        read(angular_debug_unit,'(2(1x,i2))') bra,ket
        if (bra /= 17 .or. ket /= 9) error stop "Coulomb pair trace"
    end do
    read(angular_debug_unit,'(2(1x,i2))') bra,ket
    if (bra /= 19 .or. ket /= 8) error stop "Breit pair trace"
    read(angular_debug_unit,'(2(1x,i2))') bra,ket
    if (bra /= 21 .or. ket /= 7) error stop "Direct Breit trace"
    read(angular_debug_unit,*,iostat=status) bra
    if (.not.is_iostat_end(status)) error stop "Unexpected trace record"
    close(angular_debug_unit)
    call check_terms(count,n)
end program collector_observed
