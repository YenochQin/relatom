! Dedicated ordered projection. The normal estimator and solver keep their single pass.
module radial_orbital_projection
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use radial_grid_state, only: radial_point_count, transformed_grid_step
    use radial_wavefunctions, only: radial_orbital_set
    use radial_orbital_mapping, only: stored_wavefunction, orbital_label
    use radial_subspace_analysis, only: rank_block, analyze_residuals, gram_matrix, overlap
    implicit none (type, external)
    private
    public :: projection_report, project_additional_orbitals

    type :: projection_step
        real(real64), allocatable :: coefficients(:,:)
        real(real64) :: residual(2) = 0, remaining(2) = 0, eta = 0, tail_loss = 0, near_change = 0
        real(real64) :: input_origin = 0, origin = 0, final_error = 0, pretrim_error = 0
        integer :: endpoint(2) = 0, trimmed = 0, phase = 1, passes = 0
        logical :: normalized = .false., checked = .false., accepted = .false.
    end type
    type :: projection_report
        real(real64), allocatable :: before(:,:), after(:,:), norms(:)
        type(projection_step), allocatable :: step(:)
        type(rank_block), allocatable :: blocks(:)
        integer :: block_count = 0, failed_column = 0
        real(real64) :: tolerance, eta_floor, tail_cutoff
        character(:), allocatable :: rejection
    end type
contains
    ! Keep the original columns until all groups pass. Only quadrature scratch is shared.
    subroutine project_additional_orbitals(data, group, report)
        type(stored_wavefunction), intent(inout) :: data
        integer, intent(in) :: group(:)
        type(projection_report), intent(out) :: report
        type(radial_orbital_set), allocatable :: r
        integer :: n

        n = size(group)
        allocate(report%step(n),report%blocks(2*n),report%norms(n))
        ! Linear roundoff budget for two-component sums, two passes and verification.
        report%tolerance = 16*epsilon(1.0_real64)*max(radial_point_count,n)
        ! The origin and both components incur a separate cancellation error.
        ! Bound one unit-scale rounding error after amplification by the same budget.
        report%eta_floor = max(sqrt(report%tolerance),epsilon(1.0_real64)/report%tolerance)
        report%tail_cutoff = 0.01_real64*transformed_grid_step**6
        r = data%radial
        call project_ordered(r,data, group, report)
        if (.not. allocated(report%rejection)) call move_alloc(r,data%radial)
    end subroutine

    subroutine project_ordered(r,data, group, report)
        type(radial_orbital_set), intent(inout) :: r
        type(stored_wavefunction), intent(in) :: data
        integer, intent(in) :: group(:)
        type(projection_report), intent(inout) :: report
        integer :: i, j, base, first, last, n, g
        character(:), allocatable :: problem

        n = size(group)
        base = count(group == 0)
        do i = 1, n
            report%failed_column = i
            if (.not. safe_column(r,i) .or. r%last_grid_index(i) < 3 .or. &
                abs(r%large_components(1,i)) > 0 .or. abs(r%small_components(1,i)) > 0) then
                report%rejection = "Invalid origin, extent or unsafe magnitude"
                return
            end if
        end do
        call gram_matrix(r,data%kappa,report%before)
        do i = 1, n
            report%failed_column = i
            if (.not. all(ieee_is_finite(report%before(:,i))) .or. report%before(i,i) <= 0.0_real64) then
                report%rejection = "Nonpositive norm or invalid overlap"
                return
            end if
            report%norms(i) = sqrt(report%before(i,i))
            if (report%norms(i) < 1.0e-50_real64) then
                report%rejection = "Input norm below safe scaling range"
                return
            end if
            if (i > base) cycle
            if (abs(report%before(i,i)-1) > report%tolerance) then
                report%rejection = "Protected orbital is not normalized"
                return
            end if
            do j = 1, i-1
                if (abs(report%before(j,i)) > report%tolerance) then
                    report%rejection = "Protected orbital overlaps "//orbital_label(data%n(j),data%kappa(j))
                    return
                end if
            end do
        end do

        ! First the entire batch against the base, then each group against its
        ! accepted prefix. Neither diagnostic can rotate or reorder output columns.
        call rank_test(-1,base+1,n)
        if (allocated(report%rejection)) return
        first = base+1
        do g = 1, maxval(group)
            last = first+count(group == g)-1
            call rank_test(g,first,last)
            if (allocated(report%rejection)) return
            do i = first, last
                report%failed_column = i
                call project(i,i-1)
                if (allocated(report%rejection)) return
                call normalize_and_trim(r,i,data,report)
                if (allocated(report%rejection)) return
            end do
            first = last+1
        end do
        call gram_matrix(r,data%kappa,report%after)
        report%failed_column = 0
    contains
        subroutine project(col, prefix)
            integer, intent(in) :: col, prefix

            ! Always restart from the unprojected input, including its zero padding.
            r%large_components(:,col) = data%radial%large_components(:,col)
            r%small_components(:,col) = data%radial%small_components(:,col)
            r%last_grid_index(col) = data%radial%last_grid_index(col)
            r%origin_parameters(col) = data%radial%origin_parameters(col)
            call mgs2(r,col,prefix,data%kappa,report%norms(col),report%step(col),report%rejection)
        end subroutine

        subroutine rank_test(id, lo, hi)
            integer, intent(in) :: id, lo, hi
            integer :: col, k, index
            integer, allocatable :: indices(:)

            do col = lo, hi
                report%failed_column = col
                call project(col,lo-1)
                if (allocated(report%rejection)) return
            end do
            do col = lo, hi
                k = data%kappa(col)
                if (any(data%kappa(lo:col-1) == k)) cycle
                indices = pack([(index,index=lo,hi)],data%kappa(lo:hi) == k)
                index = report%block_count+1
                call analyze_residuals(r,report%blocks(index),indices,id,k,report%norms,report%tolerance,problem)
                report%block_count = index
                if (allocated(problem)) then
                    report%failed_column = indices(minloc(report%step(indices)%eta,dim=1))
                    report%rejection = problem
                    return
                end if
            end do
        end subroutine
    end subroutine

    logical function safe_column(r,i)
        type(radial_orbital_set), intent(in) :: r
        integer, intent(in) :: i
        ! Same magnitude envelope as wavefunction-quality. Check intermediates
        ! before feeding products back into the origin fit.
        safe_column = max(maxval(abs(r%large_components(:,i))),maxval(abs(r%small_components(:,i))), &
            abs(r%origin_parameters(i))) <= 1.0e50_real64
    end function

    subroutine mgs2(r,i,prefix,kappa,norm,step,problem)
        type(radial_orbital_set), intent(inout) :: r
        integer, intent(in) :: i,prefix,kappa(:)
        real(real64), intent(in) :: norm
        type(projection_step), intent(out) :: step
        character(:), allocatable, intent(out) :: problem
        integer :: pass,j,last
        real(real64) :: c,squared

        step%input_origin = r%origin_parameters(i)
        allocate(step%coefficients(prefix,2),source=0.0_real64)
        do pass = 1, 2
            do j = 1, prefix
                if (kappa(j) /= kappa(i)) cycle
                c = overlap(r,j,r,i)
                if (.not. ieee_is_finite(c)) then
                    problem = "Invalid projection coefficient"
                    return
                end if
                step%coefficients(j,pass) = c
                last = max(r%last_grid_index(i),r%last_grid_index(j))
                r%last_grid_index(i) = last
                r%large_components(:last,i) = r%large_components(:last,i)-c*r%large_components(:last,j)
                r%small_components(:last,i) = r%small_components(:last,i)-c*r%small_components(:last,j)
                r%origin_parameters(i) = r%origin_parameters(i)-c*r%origin_parameters(j)
                if (.not. safe_column(r,i)) then
                    problem = "Unsafe projection magnitude"
                    return
                end if
            end do
            squared = overlap(r,i,r,i)
            if (.not. ieee_is_finite(squared) .or. squared < 0) then
                problem = "Invalid residual norm"
                return
            end if
            step%passes = pass
            step%remaining(pass) = sqrt(squared)
            step%endpoint(pass) = r%last_grid_index(i)
            step%residual(pass) = largest_overlap(r,i,prefix,kappa)
        end do
        step%eta = step%remaining(2)/norm
    end subroutine

    real(real64) function largest_overlap(r,i,prefix,kappa) result(worst)
        type(radial_orbital_set), intent(in) :: r
        integer, intent(in) :: i,prefix,kappa(:)
        integer :: j
        worst = 0
        do j = 1, prefix
            if (kappa(j) == kappa(i)) worst = max(worst,abs(overlap(r,j,r,i)))
        end do
    end function

    subroutine normalize_and_trim(r,i,data,report)
        type(radial_orbital_set), intent(inout) :: r
        integer, intent(in) :: i
        type(stored_wavefunction), intent(in) :: data
        type(projection_report), intent(inout) :: report
        real(real64) :: scale, before, after, alignment
        integer :: last

        associate(step => report%step(i))
            if (.not. ieee_is_finite(step%eta) .or. step%eta <= report%eta_floor) then
                report%rejection = "Residual below resolution or excessive amplification"
                return
            end if
            alignment = overlap(data%radial,i,r,i)
            if (.not. ieee_is_finite(alignment) .or. abs(alignment) <= 0) then
                report%rejection = "Indeterminate phase"
                return
            end if
            step%phase = merge(1,-1,alignment > 0)
            scale = step%phase/step%remaining(2)
            last = r%last_grid_index(i)
            r%large_components(:last,i) = scale*r%large_components(:last,i)
            r%small_components(:last,i) = scale*r%small_components(:last,i)
            r%origin_parameters(i) = scale*r%origin_parameters(i)
            if (.not. safe_column(r,i)) then
                report%rejection = "Unsafe normalized magnitude"
                return
            end if
            step%normalized = .true.
            step%origin = r%origin_parameters(i)
            before = overlap(r,i,r,i)
            step%pretrim_error = max(abs(before-1),largest_overlap(r,i,i-1,data%kappa))
            do while (last > 0)
                if (abs(r%large_components(last,i)) >= report%tail_cutoff) exit
                if (last <= 6) step%near_change = max(step%near_change,abs(r%large_components(last,i)), &
                    abs(r%small_components(last,i)))
                r%large_components(last,i) = 0
                r%small_components(last,i) = 0
                last = last-1
            end do
            step%trimmed = last
            if (last < 3) then
                report%rejection = "Tail trimming removed radial support"
                return
            end if
            r%last_grid_index(i) = last
            after = overlap(r,i,r,i)
            step%checked = .true.
            step%tail_loss = before-after
            step%final_error = max(abs(after-1),largest_overlap(r,i,i-1,data%kappa))
            if (.not. ieee_is_finite(after) .or. abs(step%tail_loss) > report%tolerance .or. &
                step%pretrim_error > report%tolerance .or. step%near_change > report%tolerance .or. &
                step%final_error > report%tolerance) then
                report%rejection = "Normalization or orthogonality outside budget after trimming"
                return
            end if
            step%accepted = .true.
        end associate
    end subroutine
end module radial_orbital_projection
