! Order and project all orbitals of a single kappa. The phase reference is
! the previous physical column, including the pre-damping target spinor.
module kappa_projection
    use iso_fortran_env, only: real64
    use grasp_parameters,    only: max_orbitals,max_radial_points
    use atomic_calculation_state, only: working_tolerance
    use orbital_csf_basis, only: orbital_kappa, orbital_energy_parameters
    use scf_orbital_order, only: orbital_update_order
    use correlation_orbital_flags, only: is_correlation_orbital
    use fixed_orbital_flags, only: is_orbital_fixed
    use radial_status, only: radial_issue, positive_finite
    use ieee_arithmetic, only: ieee_is_finite
    use scf_iteration_state, only: orbital_self_consistency_errors
    use radial_wavefunctions, only: orbitals => current_radial_orbitals
    use scf_policy, only: correlation_phase
    use radial_dirac_workspace, only: trial_large_component,trial_small_component,trial_orbital_last_grid_index
    use radial_grid_state, only: radial_point_count
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap
    implicit none (type,external)
    private
    public :: projection_order, initialize_projection, subtract_column, normalize_column
    public :: projection_norm, find_support, trim_column, choose_phase, orient_column

    type, public :: projection
        integer :: orbital, support, last, previous_last, phase
        real(real64) :: previous(max_radial_points,2)
        real(real64) :: overlap, norm_squared, normalization
        logical :: continuous, ambiguous
    end type
contains

    ! Production quadrature on the common support, using the column
    ! saved before this update rather than the already damped trial.
    real(real64) function previous_overlap(index,previous,last) result(value)
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use radial_grid_state, only: radial_grid_derivative
        use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
        use radial_quadrature, only: integrate_radial_grid
        integer, intent(in) :: index,last
        real(real64), intent(in) :: previous(:,:)
        integer :: n

        n = min(last,orbitals%last_grid_index(index))
        integration_last_index = n
        radial_workspace_a(1) = 0
        radial_workspace_a(2:n) = (previous(2:n,1)*orbitals%large_components(2:n,index) + &
            previous(2:n,2)*orbitals%small_components(2:n,index))*radial_grid_derivative(2:n)
        call integrate_radial_grid(value)
    end function

    subroutine projection_order(update_order_count,target_orbital_index,sort_by_consistency,kindx, &
        fixed_orbital_count,same_kappa_count,issue)
        integer, intent(in) :: update_order_count,target_orbital_index
        logical, intent(in) :: sort_by_consistency
        integer, intent(out) :: kindx(max_orbitals),fixed_orbital_count,same_kappa_count
        type(radial_issue), intent(out) :: issue
        integer :: target_kappa, working_order_position, candidate_orbital_index, insertion_position
        integer :: noncorrelation_orbital_count, comparison_orbital_index, comparison_order_position
        real(real64) :: energy
        fixed_orbital_count = 0
        target_kappa = orbital_kappa(target_orbital_index)

        ! Find orbitals of the same kappa as orbital jp.
        same_kappa_count = 0
        do working_order_position = 1, update_order_count
            candidate_orbital_index = orbital_update_order(working_order_position)
            if (orbital_kappa(candidate_orbital_index) /= target_kappa) cycle
            same_kappa_count = same_kappa_count + 1
            kindx(same_kappa_count) = candidate_orbital_index
        end do

        ! Find fixed orbitals and separate them from the rest.

        insertion_position = 0
        noncorrelation_orbital_count = 0
        do working_order_position = 1, same_kappa_count
            candidate_orbital_index = kindx(working_order_position)
            if (is_orbital_fixed(candidate_orbital_index)) then

                insertion_position = insertion_position + 1

                ! Shift array elements rather than exchanging
                kindx(working_order_position:1+insertion_position:(-1)) = kindx(working_order_position-1:insertion_position:(-1))

                kindx(insertion_position) = candidate_orbital_index

            else if (.not.is_correlation_orbital(candidate_orbital_index)) then
                noncorrelation_orbital_count = noncorrelation_orbital_count + 1
            end if
        end do
        fixed_orbital_count = insertion_position

        if (sort_by_consistency) then

            ! Separate correlation from non-correlation orbitals

            insertion_position = fixed_orbital_count
            do working_order_position = fixed_orbital_count + 1, same_kappa_count
                candidate_orbital_index = kindx(working_order_position)
                if (is_correlation_orbital(candidate_orbital_index)) cycle

                insertion_position = insertion_position + 1

                ! Shift array elements rather than exchanging
                kindx(working_order_position:1+insertion_position:(-1)) = kindx(working_order_position-1:insertion_position:(-1))

                kindx(insertion_position) = candidate_orbital_index
            end do

            do working_order_position = fixed_orbital_count+1,fixed_orbital_count+noncorrelation_orbital_count
                candidate_orbital_index = kindx(working_order_position)
                energy = orbital_energy_parameters(candidate_orbital_index)
                if (.not.ieee_is_finite(energy)) then
                    issue = radial_issue("orthogonalization","nonfinite_sort_energy",orbital=candidate_orbital_index)
                    return
                end if
                if (abs(energy)<sqrt(tiny(energy)).or.abs(energy)>sqrt(huge(energy))) then
                    issue = radial_issue("orthogonalization","invalid_sort_denominator",orbital=candidate_orbital_index)
                    return
                end if
            end do

            ! Sort varied non-correlation orbitals using the energy-scaled error.

            do working_order_position = fixed_orbital_count + 1, fixed_orbital_count + noncorrelation_orbital_count
                candidate_orbital_index = kindx(working_order_position)
                do comparison_order_position = working_order_position + 1, fixed_orbital_count + noncorrelation_orbital_count
                    comparison_orbital_index = kindx(comparison_order_position)
                    if (orbital_self_consistency_errors(comparison_orbital_index)/orbital_energy_parameters &
                        (comparison_orbital_index)**2 >= &
                        orbital_self_consistency_errors(candidate_orbital_index)/orbital_energy_parameters &
                            (candidate_orbital_index)**2) cycle

                    kindx(comparison_order_position) = candidate_orbital_index
                    candidate_orbital_index = comparison_orbital_index
                end do
                kindx(working_order_position) = candidate_orbital_index
            end do

            ! Sort correlation orbitals by unscaled error.

            do working_order_position = fixed_orbital_count + noncorrelation_orbital_count + 1, same_kappa_count
                candidate_orbital_index = kindx(working_order_position)
                do comparison_order_position = working_order_position + 1, same_kappa_count
                    comparison_orbital_index = kindx(comparison_order_position)
                    if (orbital_self_consistency_errors(comparison_orbital_index) >= orbital_self_consistency_errors &
                        (candidate_orbital_index)) cycle

                    kindx(comparison_order_position) = candidate_orbital_index
                    candidate_orbital_index = comparison_orbital_index
                end do
                kindx(working_order_position) = candidate_orbital_index
            end do

        end if
    end subroutine projection_order

    subroutine initialize_projection(col,target_orbital_index,issue)
        type(projection), intent(inout) :: col
        integer, intent(in) :: target_orbital_index
        type(radial_issue), intent(out) :: issue
        col%support = orbitals%last_grid_index(col%orbital)

        col%continuous = correlation_phase=="overlap".and.is_correlation_orbital(col%orbital)
        if (col%continuous) then
            ! Damping swaps the target old column into the trial workspace
            ! on every rank. Other columns have not yet been projected.
            col%previous_last = col%support
            if (col%orbital==target_orbital_index) col%previous_last = trial_orbital_last_grid_index
            if (col%previous_last<2.or.col%previous_last>radial_point_count) then
                issue = radial_issue("correlation_phase","invalid_reference",orbital=col%orbital)
                return
            end if
            associate(n=>col%previous_last,k=>col%orbital)
                if (k==target_orbital_index) then
                    col%previous(:n,1) = trial_large_component(:n)
                    col%previous(:n,2) = trial_small_component(:n)
                else
                    col%previous(:n,1) = orbitals%large_components(:n,k)
                    col%previous(:n,2) = orbitals%small_components(:n,k)
                end if
            end associate
        end if
    end subroutine

    subroutine subtract_column(col,reference_orbital_index,issue)
        type(projection), intent(inout) :: col
        integer, intent(in) :: reference_orbital_index
        type(radial_issue), intent(out) :: issue
        col%overlap = integrate_weighted_radial_overlap(col%orbital,reference_orbital_index,0)

        if (.not.ieee_is_finite(col%overlap)) then
            issue = radial_issue("orthogonalization","invalid_overlap",orbital=col%orbital)
            return
        end if
        ! Schmidt orthogonalise

        orbitals%origin_parameters(col%orbital) = &
            orbitals%origin_parameters(col%orbital) - col%overlap*orbitals%origin_parameters &
            (reference_orbital_index)
        col%last = max(orbitals%last_grid_index(col%orbital), &
            orbitals%last_grid_index(reference_orbital_index))
        col%support = max(col%support,orbitals%last_grid_index(reference_orbital_index))

        orbitals%large_components(:col%last,col%orbital) = &
            orbitals%large_components(:col%last,col%orbital) - col%overlap* &
            orbitals%large_components(:col%last,reference_orbital_index)
        orbitals%small_components(:col%last,col%orbital) = &
            orbitals%small_components(:col%last,col%orbital) - col%overlap* &
            orbitals%small_components(:col%last,reference_orbital_index)
    end subroutine

    subroutine projection_norm(col,issue)
        type(projection), intent(inout) :: col
        type(radial_issue), intent(out) :: issue
        col%last = col%support

        orbitals%last_grid_index(col%orbital) = col%last
        col%norm_squared = integrate_weighted_radial_overlap(col%orbital,col%orbital,0)
        if (.not.positive_finite(col%norm_squared)) then
            issue = radial_issue("orthogonalization","invalid_projected_norm",orbital=col%orbital)
            return
        end if
        col%normalization = 1.0_real64/sqrt(col%norm_squared)
    end subroutine

    subroutine normalize_column(col,issue)
        type(projection), intent(inout) :: col
        type(radial_issue), intent(out) :: issue
        if (.not.col%continuous.and.orbitals%origin_parameters(col%orbital)<0) &
            col%normalization = -col%normalization

        orbitals%origin_parameters(col%orbital) = col%normalization*orbitals%origin_parameters &
            (col%orbital)
        orbitals%large_components(2:col%last,col%orbital) = &
            col%normalization*orbitals%large_components(2:col%last,col%orbital)
        orbitals%small_components(2:col%last,col%orbital) = &
            col%normalization*orbitals%small_components(2:col%last,col%orbital)

        associate(k=>col%orbital, n=>col%last)
            if (.not.ieee_is_finite(orbitals%origin_parameters(k)).or. &
                .not.all(ieee_is_finite(orbitals%large_components(:n,k))).or. &
                .not.all(ieee_is_finite(orbitals%small_components(:n,k)))) then
                issue = radial_issue("orthogonalization","nonfinite_column",orbital=k)
                return
            end if
        end associate
    end subroutine

    subroutine find_support(col,issue)
        type(projection), intent(inout) :: col
        type(radial_issue), intent(out) :: issue
        real(real64) :: eps
        eps=0.01_real64*working_tolerance
        do while (col%last>0)
            if (abs(orbitals%large_components(col%last,col%orbital))>=eps) exit
            col%last=col%last-1
        end do
        if (col%last<=1) issue=radial_issue("orthogonalization","empty_tail",1,col%orbital)
    end subroutine

    subroutine trim_column(col)
        type(projection), intent(in) :: col
        associate(k=>col%orbital,n=>col%last,m=>col%support)
            orbitals%large_components(n+1:m,k)=0.0_real64
            orbitals%small_components(n+1:m,k)=0.0_real64
            orbitals%last_grid_index(k)=n
        end associate
    end subroutine

    subroutine choose_phase(col,issue)
        type(projection), intent(inout) :: col
        type(radial_issue), intent(out) :: issue
        real(real64), parameter :: ambiguity=sqrt(epsilon(1.0_real64))
        associate(k=>col%orbital)
            col%overlap = previous_overlap(k,col%previous,col%previous_last)
            if (.not.ieee_is_finite(col%overlap)) then
                issue = radial_issue("correlation_phase","nonfinite_overlap",orbital=k)
                return
            end if
            col%ambiguous = abs(col%overlap)<=ambiguity
            col%phase = merge(-1,1,col%overlap<0)
            if (col%ambiguous) col%phase = merge(-1,1,orbitals%origin_parameters(k)<0)
        end associate
    end subroutine

    subroutine orient_column(col)
        type(projection), intent(inout) :: col

        associate(k=>col%orbital,n=>col%last)
            if (col%phase<0) then
                orbitals%origin_parameters(k) = -orbitals%origin_parameters(k)
                orbitals%large_components(:n,k) = -orbitals%large_components(:n,k)
                orbitals%small_components(:n,k) = -orbitals%small_components(:n,k)
            end if
        end associate
    end subroutine

end module kappa_projection
