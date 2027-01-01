program reference
    use log_factorial_table, only: initialize_log_factorial_table
    use iso_fortran_env, only: real64
    use quasispin_cg_rank_half, only: evaluate_quasispin_cg_rank_half
    use wigner_6j_with_j_four, only: wigner_6j_j_four
    use wigner_6j_triangle_selection, only: allows_wigner_6j_triangles
    implicit none (type,external)
    real(real64) :: value
    integer :: a,b,c,d,e
    call initialize_log_factorial_table
    do a=0,11
        do b=-a,a,2
            do c=1,-1,-2
                do d=abs(a-1),a+1,2
                    e=b+c
                    call evaluate_quasispin_cg_rank_half(a*0.5_real64,b*0.5_real64,c*0.5_real64,d*0.5_real64,e*0.5_real64,value)
                    write(*,'(a,5i5,es26.17e3)') "cg",a,b,c,d,e,value
                end do
            end do
        end do
    end do
    do a=0,12
        do b=0,12
            do c=abs(a-b),min(a+b,12),2
                do d=0,12
                    do e=0,12
                        if (allows_wigner_6j_triangles(a,b,c,d,e,8)==0) cycle
                        call wigner_6j_j_four(a,b,c,d,e,1,value)
                        write(*,'(a,5i5,es26.17e3)') "6j",a,b,c,d,e,value
                    end do
                end do
            end do
        end do
    end do
end program
