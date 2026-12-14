program strict_warning_boundaries
    use iso_fortran_env, only: real64
    implicit none (type, external)

    call check_formatting()
    call check_text_oracle()
    call check_shell_partners()
    call check_wigner_9j()
    call check_variation_step()

contains
    subroutine check_formatting()
        use iso_fortran_env, only: int64
        integer :: power, delta, lowest
        ! The Suite's default integers have a sign bit and two's complement representation.
        lowest = 0
        lowest = ibset(lowest,bit_size(lowest)-1)
        call check_value(lowest)
        call check_value(huge(0))
        power = 1
        do
            do delta = -1, 1
                call check_value(power+delta)
                call check_value(-power+delta)
            end do
            if (int(power, int64)*10 > huge(0)) exit
            power = 10*power
        end do
    end subroutine check_formatting

    subroutine check_value(value)
        use integer_format, only: format_integer
        use integer_format_with_context, only: format_integer_with_context
        use half_integer_format, only: format_half_integer
        integer, intent(in) :: value
        integer :: width, mode
        character(32) :: text, expected

        do mode = 1, 3
            text = repeat("#", len(text))
            write(expected, "(i0)") value
            select case (mode)
            case (1)
                call format_integer(value,text,width)
            case (2)
                call format_integer_with_context(value,text,width,"boundary")
            case (3)
                if (mod(value,2) == 0) then
                    write(expected, "(i0)") value/2
                else
                    expected = trim(expected)//"/2"
                end if
                call format_half_integer(value,text,width)
            end select
            if (width /= len_trim(expected)) error stop "integer width"
            if (text(:width) /= trim(expected) .or. text(width+1:) /= repeat("#",len(text)-width)) error stop "integer text"
        end do
    end subroutine check_value

    subroutine check_text_oracle()
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels, orbital_two_j, max_orbitals
        use parsjl_i, only: parsjl
        use prsrcn_i, only: prsrcn
        integer :: occupation(max_orbitals), momenta(4), count, status, i
        character(256) :: record
        character(10), parameter :: bad_j(*) = [character(10) :: "/2","1/","1/3","2/2/2","2147483647"]
        character(10), parameter :: bad_occ(*) = [character(10) :: ")","1s(","1s()","( 1)","1s(1))","1s(1) 2s"]
        orbital_count=2
        orbital_principal_n(:2)=[1,2]
        orbital_symmetry_labels(:2)="s "
        orbital_two_j(:2)=1
        record="  1s ( 1)  2s ( 2)"
        call prsrcn(record,0,occupation,status)
        if (status /= 0 .or. any(occupation(:2) /= [1,2])) error stop "peel occupations"
        do i=1,size(bad_occ)
            record=bad_occ(i)
            call prsrcn(record,0,occupation,status)
            if (status==0) error stop "invalid occupation accepted"
        end do
        record=" ; 3/2, 1;"
        call parsjl(1,0,record,len_trim(record),momenta,count,status)
        if (status/=0 .or. count/=2 .or. any(momenta(:2)/=[3,2])) error stop "angular fields"
        record=" "
        call parsjl(1,0,record,0,momenta,count,status)
        if (status/=0 .or. count/=0) error stop "empty subshell coupling"
        do i=1,size(bad_j)
            record=bad_j(i)
            call parsjl(1,0,record,len_trim(record),momenta,count,status)
            if (status==0) error stop "invalid angular field accepted"
        end do
    end subroutine check_text_oracle

    subroutine check_shell_partners()
        use jj2lsj_conversion, only: ls_jj_recoupling_coefficient
        integer :: partner
        integer, parameter :: lower(*)=[-1,1,1,1,3,3], upper(*)=[1,1,-1,-1,1,1], lower_count(*)=[0,0,1,0,0,1]
        integer, parameter :: expected(*)=[1,1,1,0,1,0]
        real(real64) :: value
        do partner=1,size(expected)
            value=ls_jj_recoupling_coefficient(0,1,0,0,0,1,1,lower(partner),lower_count(partner),0,1,upper(partner),0,1)
            if (abs(value-expected(partner)) > epsilon(value)) error stop "single j=1/2 occupation"
        end do
    end subroutine check_shell_partners

    subroutine check_wigner_9j()
        use log_factorial_table, only: initialize_log_factorial_table
        use physical_constants, only: initialize_physical_constants
        integer :: position, twice_j(9)

        call initialize_physical_constants()
        call initialize_log_factorial_table()
        ! Exact 9j references. The first two products of doubled arguments are 2**36 and 2**32.
        twice_j = 16
        call check_symbol(twice_j, 57234457.0_real64 / 93271169290.0_real64)
        call check_symbol([8,8,16, 8,16,16, 16,16,8], -305.0_real64 / 66814488.0_real64)
        ! Eight unit angular momenta give the same phase for every zero position.
        do position = 1, 9
            twice_j = 2
            twice_j(position) = 0
            call check_symbol(twice_j, 1.0_real64 / 18.0_real64)
        end do
    end subroutine check_wigner_9j

    subroutine check_symbol(twice_j, expected)
        use ieee_arithmetic, only: ieee_is_finite
        use wigner_9j, only: wigner_9j_value
        integer, intent(in) :: twice_j(9)
        real(real64), intent(in) :: expected
        integer :: status
        real(real64) :: value

        call wigner_9j_value(twice_j(1),twice_j(2),twice_j(3),twice_j(4),twice_j(5),twice_j(6), &
            twice_j(7),twice_j(8),twice_j(9),0,status,value)
        if (status /= 1 .or. .not. ieee_is_finite(value)) error stop "Wigner 9j invalid result"
        if (abs(value-expected) > epsilon(value)) error stop "Wigner 9j zero dispatch"
    end subroutine check_symbol

    subroutine check_variation_step()
        use solve_radial_orbital_interface, only: choose_variation_step
        real(real64) :: step
        logical :: found
        call choose_variation_step([0.0_real64],[1.0_real64],-1.0_real64,1.0_real64,step,found)
        if (found) error stop "all-zero matching window"
        call choose_variation_step([1.0_real64],[1.0_real64],-1.0_real64,1.0_real64,step,found)
        if (.not. found .or. abs(step-1) > epsilon(step)) error stop "zero and positive trial"
        call choose_variation_step([-1.0_real64],[1.0_real64],-1.0_real64,1.0_real64,step,found)
        if (found) error stop "negative and zero trial"
        call choose_variation_step([1.0_real64,-11.0_real64],[2.0_real64,1.0_real64],-1.0_real64,1.0_real64,step,found)
        if (.not. found .or. abs(step-1) > epsilon(step)) error stop "negative dominant component"
    end subroutine check_variation_step
end program strict_warning_boundaries
