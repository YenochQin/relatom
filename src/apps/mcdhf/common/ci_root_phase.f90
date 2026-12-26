! Select the phase of a CI root by its first largest component.
module ci_root_phase
    use, intrinsic :: iso_fortran_env, only: real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use input_error_handling, only: abort_input
    implicit none (type, external)
    private
    public :: orient_ci_root, damp_ci_roots

contains

    ! Once a column changes, later roots must be projected against the new
    ! columns even if their own damping factor is zero.
    subroutine damp_ci_roots(n, block_index, roots, factors, previous, vectors, abort_handler)
        use blas_lapack_interfaces, only: ddot
        integer, intent(in) :: n, block_index, roots(:)
        real(real64), intent(in) :: factors(size(roots)), previous(n,size(roots))
        real(real64), intent(inout) :: vectors(n,size(roots))
        procedure(abort_input), optional :: abort_handler
        integer :: level, earlier
        real(real64) :: factor, overlap
        logical :: damping_started

        damping_started = .false.
        do level = 1, size(roots)
            factor = factors(level)
            if (factor /= 0.0_real64) then
                damping_started = .true.
                vectors(:,level) = (1.0_real64-factor)*vectors(:,level) + factor*previous(:,level)
                call orient_ci_root(vectors(:,level),block_index,roots(level),"damping",.true.,abort_handler)
            end if
            if (.not. damping_started) cycle
            do earlier = level-1, 1, -1
                overlap = ddot(n,vectors(:,level),1,vectors(:,earlier),1)
                if (overlap == 0.0_real64) cycle
                vectors(:,level) = vectors(:,level) - overlap*vectors(:,earlier)
                call orient_ci_root(vectors(:,level),block_index,roots(level),"Schmidt projection",.true.,abort_handler)
            end do
        end do
    end subroutine damp_ci_roots

    subroutine orient_ci_root(coefficients, block_index, root_index, stage, normalize, abort_handler)
        real(real64), intent(inout) :: coefficients(:)
        integer, intent(in) :: block_index, root_index
        character(*), intent(in) :: stage
        logical, intent(in) :: normalize
        procedure(abort_input), optional :: abort_handler
        integer :: coefficient_index, dominant_coefficient_index
        real(real64) :: coefficient_magnitude, largest_magnitude, squared_norm, signed_normalization

        dominant_coefficient_index = 0
        largest_magnitude = 0.0_real64
        do coefficient_index = 1, size(coefficients)
            coefficient_magnitude = abs(coefficients(coefficient_index))
            if (.not. ieee_is_finite(coefficient_magnitude)) &
                call fail_root("Nonfinite CI vector", stage, block_index, root_index, abort_handler)
            if (coefficient_magnitude > largest_magnitude) then
                largest_magnitude = coefficient_magnitude
                dominant_coefficient_index = coefficient_index
            end if
        end do
        if (dominant_coefficient_index == 0) call fail_root("Zero-norm CI vector", stage, block_index, root_index, abort_handler)

        if (normalize) then
            ! Rescale extreme amplitudes before squaring. A nonzero residual
            ! still has a direction even when all its squared components underflow.
            if (largest_magnitude < sqrt(tiny(largest_magnitude)) .or. &
                largest_magnitude >= sqrt(huge(largest_magnitude)/size(coefficients))) then
                coefficients = coefficients / largest_magnitude
            end if
            squared_norm = 0.0_real64
            do coefficient_index = 1, size(coefficients)
                squared_norm = squared_norm + coefficients(coefficient_index)**2
            end do
            signed_normalization = sign(1.0_real64/sqrt(squared_norm), coefficients(dominant_coefficient_index))
            coefficients = signed_normalization * coefficients
        else if (coefficients(dominant_coefficient_index) < 0.0_real64) then
            coefficients = -coefficients
        end if

    end subroutine orient_ci_root

    subroutine fail_root(reason, stage, block_index, root_index, abort_handler)
        character(*), intent(in) :: reason, stage
        integer, intent(in) :: block_index, root_index
        procedure(abort_input), optional :: abort_handler

        write(error_unit, "(4a,i0,a,i0)") reason, " after ", trim(stage), ", block ", block_index, ", root ", root_index
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_root
end module ci_root_phase
