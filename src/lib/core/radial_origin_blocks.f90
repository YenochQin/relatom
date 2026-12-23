! Solve the coupled six-point origin equations in P/r**gamma and Q/r**gamma.
module radial_origin_blocks
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use blas_lapack_interfaces, only: dgesv
    implicit none (type, external)
    private
    public :: solve_origin_blocks, origin_relative_tolerance

    real(real64), parameter :: origin_relative_tolerance = 1.0e-12_real64
contains
    ! The known first sample is already in rhs. Factor each diagonal block
    ! once, solving for its five cross couplings and its constant term.
    subroutine solve_origin_blocks(matrix, rhs, initial, solution, failed)
        real(real64), intent(in) :: matrix(10,10), rhs(10), initial(2)
        real(real64), intent(out) :: solution(10)
        logical, intent(out) :: failed

        integer, parameter :: max_updates = 36
        real(real64) :: p_map(5,6), q_map(5,6), next(10), residual(10), scale(10)
        real(real64) :: a, b, dp, dq, margin, bound(2), amplitude(2)
        integer :: step

        failed = .true.
        if (.not.all(ieee_is_finite(matrix)) .or. .not.all(ieee_is_finite(rhs))) return
        if (.not.all(ieee_is_finite(initial))) return
        if (.not.factor_block(matrix(:5,:5),matrix(:5,6:),rhs(:5),p_map)) return
        if (.not.factor_block(matrix(6:,6:),matrix(6:,:5),rhs(6:),q_map)) return

        a = maxval(sum(abs(p_map(:,:5)),dim=2))
        b = maxval(sum(abs(q_map(:,:5)),dim=2))
        margin = 1.0_real64-a*b
        if (.not.ieee_is_finite(margin) .or. margin<=0) return

        solution(:5) = initial(1)
        solution(6:) = initial(2)
        do step=0,max_updates
            next(:5) = p_map(:,6)+matmul(p_map(:,:5),solution(6:))
            next(6:) = q_map(:,6)+matmul(q_map(:,:5),solution(:5))
            if (.not.all(ieee_is_finite(next))) return

            ! Bound the remaining errors separately. A shared scale would
            ! hide the subdominant component, especially for large |kappa|.
            dp = maxval(abs(next(:5)-solution(:5)))
            dq = maxval(abs(next(6:)-solution(6:)))
            bound = [dp+a*dq,dq+b*dp]/margin
            amplitude = [maxval(abs(solution(:5))),maxval(abs(solution(6:)))]
            if (all(bound<=origin_relative_tolerance*max(amplitude,tiny(1.0_real64)))) then
                ! A rounded fixed point still has to satisfy the original equations.
                residual = rhs-matmul(matrix,solution)
                scale = abs(rhs)+matmul(abs(matrix),abs(solution))
                if (.not.all(ieee_is_finite(scale)) .or. .not.all(ieee_is_finite(residual))) return
                if (all(abs(residual)<=origin_relative_tolerance*max(scale,tiny(1.0_real64)))) then
                    failed = .false.
                    return
                end if
            end if
            solution = next
        end do
    end subroutine solve_origin_blocks

    logical function factor_block(diagonal, coupling, rhs, map) result(ok)
        real(real64), intent(in) :: diagonal(5,5), coupling(5,5), rhs(5)
        real(real64), intent(out) :: map(5,6)
        real(real64) :: lu(5,5)
        integer :: pivots(5), info

        lu = diagonal
        map(:,:5) = -coupling
        map(:,6) = rhs
        call dgesv(5,6,lu,5,pivots,map,5,info)
        ok = info==0 .and. all(ieee_is_finite(map))
    end function factor_block
end module radial_origin_blocks
