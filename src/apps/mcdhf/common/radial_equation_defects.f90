! Read-only interior diagnostics for a single saved spinor and its own EOL fields.
! No trial solve, normalization, projection, or use of mutable SCF work arrays.
module radial_equation_defects
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use radial_difference_coefficients, only: scf_origin_last
    use calculate_deferred_corrections_interface, only: deferred_correction
    implicit none (type, external)
    private
    public :: defect_measure, evaluate_radial_defects

    type :: defect_measure
        ! Indices refer to the original grid. Discrete samples label the left endpoint.
        ! An unavailable measure is never a successful zero residual.
        logical :: available = .false.
        real(real64) :: magnitude = -1, scale = -1, relative = -1
        integer :: peak_index(2) = 0
        real(real64), allocatable :: components(:,:)
    end type

contains
    ! Pass only the valid support, starting with the origin. Exchange columns
    ! are the final, reduced large and small sources, including constraints.
    pure subroutine evaluate_radial_defects(radius, jacobian, step, light_speed, kappa, binding, &
            spinor, potential, exchange, discrete, differential)
        real(real64), intent(in) :: radius(:), jacobian(:), step, light_speed, binding
        real(real64), intent(in) :: spinor(:,:), potential(:), exchange(:,:)
        integer, intent(in) :: kappa
        type(defect_measure), intent(out) :: discrete, differential
        integer :: last

        last = size(radius)
        if (last <= scf_origin_last .or. kappa == 0) return
        if (size(jacobian) /= last .or. size(potential) /= last) return
        if (any(shape(spinor) /= [last,2]) .or. any(shape(exchange) /= [last,2])) return
        if (.not.all(ieee_is_finite([step,light_speed,binding]))) return
        if (.not.all(ieee_is_finite(radius)) .or. .not.all(ieee_is_finite(jacobian))) return
        if (.not.all(ieee_is_finite(spinor)) .or. .not.all(ieee_is_finite(potential))) return
        if (.not.all(ieee_is_finite(exchange))) return
        if (step <= 0 .or. light_speed <= 0 .or. abs(radius(1)) > 0) return
        if (any(radius(2:) <= radius(:last-1)) .or. any(jacobian(2:) <= 0)) return
        if (maxval(abs(spinor)) <= 0) return

        call interval_defect(radius,jacobian,step,light_speed,kappa,binding,spinor,potential,exchange,discrete)
        ! Two or more centers are required for a radial integral.
        if (last >= 14) call derivative_defect(radius,jacobian,step,light_speed,kappa,binding, &
            spinor,potential,exchange,differential)
    end subroutine

    pure subroutine summarize(result)
        type(defect_measure), intent(inout) :: result
        integer :: component

        if (.not.all(ieee_is_finite([result%scale,result%magnitude]))) return
        if (.not.all(ieee_is_finite(result%components))) return
        if (result%scale <= 0) return
        result%relative = result%magnitude/result%scale
        do component = 1,2
            result%peak_index(component) = lbound(result%components,1)-1 + &
                maxloc(abs(result%components(:,component)),dim=1)
        end do
        result%available = .true.
    end subroutine

    ! Reconstruct M+ z(i+1) - M- z(i) - source(i) on the stored grid.
    ! Recompute deferred corrections from this spinor, never from the previous sweep.
    pure subroutine interval_defect(r,dr,h,c,kappa,energy,z,y,x,result)
        real(real64), intent(in) :: r(:),dr(:),h,c,energy,z(:,:),y(:),x(:,:)
        integer, intent(in) :: kappa
        type(defect_measure), intent(out) :: result
        real(real64) :: plus(scf_origin_last:size(r)-1,2),minus(scf_origin_last:size(r)-1,2),source(scf_origin_last:size(r)-1,2)
        real(real64) :: factor, angular, large, small, coupling(2)
        integer :: i, last

        last = size(r)
        allocate(result%components(scf_origin_last:last-1,2))
        do i=scf_origin_last,last
            factor = h*dr(i)/2
            angular = kappa*factor/r(i)
            large = -factor*((2*c*c-energy)+y(i)/r(i))/c
            small = -factor*(energy-y(i)/r(i))/c
            coupling = [angular*z(i,1)+large*z(i,2),small*z(i,1)-angular*z(i,2)]
            if (i>scf_origin_last) plus(i-1,:) = z(i,:)+coupling
            if (i<last) minus(i,:) = z(i,:)-coupling
        end do
        do i=scf_origin_last,last-1
            source(i,:) = -h/2*(dr(i)*x(i,:)/r(i)+dr(i+1)*x(i+1,:)/r(i+1))
            source(i,1) = source(i,1)+deferred_correction(z(:,1),i)
            source(i,2) = source(i,2)+deferred_correction(z(:,2),i)
        end do
        result%components = plus-minus-source
        result%magnitude = norm2(result%components)
        result%scale = norm2(plus)+norm2(minus)+norm2(source)
        call summarize(result)
    end subroutine

    ! Independent of the interval recurrence. Centered row of the 13-point
    ! derivative stencil in t, divided by h dr/dt. No deferred correction.
    pure subroutine derivative_defect(r,dr,h,c,kappa,energy,z,y,x,result)
        real(real64), intent(in) :: r(:),dr(:),h,c,energy,z(:,:),y(:),x(:,:)
        integer, intent(in) :: kappa
        type(defect_measure), intent(out) :: result
        real(real64), parameter :: weights(6) = [6.0_real64/7,-15.0_real64/56,5.0_real64/63, &
            -1.0_real64/56,1.0_real64/385,-1.0_real64/5544]
        real(real64) :: terms(7:size(r)-6,2,4),sqrt_weight(7:size(r)-6),width
        integer :: i,offset,last,term

        last = size(r)-6
        allocate(result%components(7:last,2))
        do i=7,last
            terms(i,:,1) = 0
            do offset=1,6
                terms(i,:,1) = terms(i,:,1)+weights(offset)*(z(i+offset,:)-z(i-offset,:))
            end do
            terms(i,:,1) = terms(i,:,1)/(h*dr(i))
            terms(i,:,2) = kappa*[z(i,1),-z(i,2)]/r(i)
            terms(i,:,3) = -[(2*c*c-energy+y(i)/r(i))*z(i,2),(energy-y(i)/r(i))*z(i,1)]/c
            terms(i,:,4) = x(i,:)/r(i)
            result%components(i,:) = sum(terms(i,:,:),dim=2)
            ! Trapezoid in physical radius over the evaluated centers only.
            width = (r(min(i+1,last))-r(max(i-1,7)))/2
            sqrt_weight(i) = sqrt(width)
            terms(i,:,:) = terms(i,:,:)*sqrt_weight(i)
        end do
        result%magnitude = c*norm2(result%components*spread(sqrt_weight,2,2))
        result%scale = 0
        do term=1,4
            result%scale = result%scale+c*norm2(terms(:,:,term))
        end do
        call summarize(result)
    end subroutine
end module radial_equation_defects
