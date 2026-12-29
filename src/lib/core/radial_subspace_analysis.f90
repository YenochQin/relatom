! Production Gram spectra and a second, fixed positive metric for rank decisions.
module radial_subspace_analysis
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use blas_lapack_interfaces, only: dsyev, dgesvd
    use radial_wavefunctions, only: radial_orbital_set
    use radial_grid_state, only: radial_grid, radial_point_count
    use weighted_radial_overlap, only: overlap => radial_pair_overlap
    implicit none (type, external)
    private
    public :: rank_block, analyze_residuals, gram_matrix, overlap

    type :: rank_block
        integer :: group, kappa, gram_rank = 0, svd_rank = 0
        integer, allocatable :: columns(:)
        real(real64), allocatable :: gram(:,:), eigenvalues(:), singular(:), scales(:)
        real(real64) :: cutoff = 0, svd_cutoff = 0
    end type
contains
    subroutine gram_matrix(r,kappa, matrix)
        type(radial_orbital_set), intent(in) :: r
        integer, intent(in) :: kappa(:)
        real(real64), allocatable, intent(out) :: matrix(:,:)
        integer :: i,j

        allocate(matrix(size(kappa),size(kappa)),source=0.0_real64)
        do i = 1, size(kappa)
            do j = 1, i
                if (kappa(i) /= kappa(j)) cycle
                matrix(i,j) = overlap(r,i,r,j)
                matrix(j,i) = matrix(i,j)
            end do
        end do
    end subroutine

    ! Compare residual directions in units of their *original* norms. Normalizing
    ! each residual would conceal almost complete loss into the preceding space.
    subroutine analyze_residuals(r, block, columns, group, kappa, norms, tolerance, problem)
        type(radial_orbital_set), intent(in) :: r
        type(rank_block), intent(out) :: block
        integer, intent(in) :: columns(:), group, kappa
        real(real64), intent(in) :: norms(:), tolerance
        character(:), allocatable, intent(out) :: problem
        real(real64), allocatable :: matrix(:,:), samples(:,:), weights(:), work(:)
        real(real64) :: u(1,1), vt(1,1)
        integer :: i,j,n,m,info,col

        block%group = group
        block%kappa = kappa
        block%columns = columns
        n = size(columns)
        m = radial_point_count
        allocate(block%gram(n,n),block%scales(n),block%eigenvalues(n),block%singular(n))
        allocate(matrix(n,n),samples(2*m,n),weights(m),work(5*n+2*m))
        ! Trapezoidal dr on the full rebuilt mesh. Padded zeros keep the weights
        ! independent of both the orbital pair and the fitted origin power.
        weights(1) = 0
        weights(2:m-1) = sqrt(0.5_real64*(radial_grid(3:m)-radial_grid(:m-2)))
        weights(m) = sqrt(0.5_real64*(radial_grid(m)-radial_grid(m-1)))
        do i = 1, n
            col = columns(i)
            samples(:m,i) = weights*r%large_components(:m,col)/norms(col)
            samples(m+1:,i) = weights*r%small_components(:m,col)/norms(col)
            do j = 1, i
                block%gram(i,j) = overlap(r,col,r,columns(j))
                block%gram(j,i) = block%gram(i,j)
                matrix(i,j) = block%gram(i,j)/norms(col)/norms(columns(j))
                matrix(j,i) = matrix(i,j)
            end do
            block%scales(i) = sqrt(max(0.0_real64,block%gram(i,i)))
        end do
        if (.not. all(ieee_is_finite(matrix)) .or. .not. all(ieee_is_finite(samples))) then
            problem = "Nonfinite residual matrix"
            return
        end if
        call dsyev('N','U',n,matrix,n,block%eigenvalues,work,size(work),info)
        if (info /= 0) then
            problem = "Gram eigensolver failed"
            return
        end if
        block%singular = 0
        call dgesvd('N','N',2*m,n,samples,2*m,block%singular,u,1,vt,1,work,size(work),info)
        if (info /= 0) then
            problem = "Residual SVD failed"
            return
        end if
        if (.not. all(ieee_is_finite(block%eigenvalues)) .or. .not. all(ieee_is_finite(block%singular))) then
            problem = "Nonfinite residual spectrum"
            return
        end if
        block%cutoff = tolerance*max(1.0_real64,block%eigenvalues(n))
        block%svd_cutoff = sqrt(tolerance)*max(1.0_real64,block%singular(1))
        block%gram_rank = count(block%eigenvalues > block%cutoff)
        block%svd_rank = count(block%singular > block%svd_cutoff)
        if (block%gram_rank /= block%svd_rank) then
            problem = "Unresolved rank: production Gram and weighted SVD disagree"
        else if (block%gram_rank < n) then
            problem = "Rank deficient or unresolved residual directions"
        end if
    end subroutine
end module radial_subspace_analysis
