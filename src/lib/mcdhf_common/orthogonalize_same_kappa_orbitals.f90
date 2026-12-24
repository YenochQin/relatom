! Orthogonalize radial orbitals within a common Dirac kappa symmetry.
module orthogonalize_same_kappa_orbitals_interface
    use iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private
    public :: orthogonalize_same_kappa_orbitals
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

    ! Gather the selected kappa from the first nw entries of orbital_update_order, with fixed orbitals first.
    ! When lsort is set, order varied non-correlation orbitals by increasing error/E**2 and correlation orbitals by error.
    ! Project each varied spinor against the earlier orbitals in the resulting order.
    subroutine orthogonalize_same_kappa_orbitals(update_order_count, target_orbital_index, sort_by_consistency, &
        issue, recording, reference, phase_codes)
        ! Module dependencies
        use grasp_parameters,    only: max_orbitals
        use atomic_calculation_state, only: working_tolerance
        use orbital_csf_basis, only: orbital_kappa, orbital_energy_parameters
        use scf_orbital_order, only: orbital_update_order
        use correlation_orbital_flags, only: is_correlation_orbital
        use fixed_orbital_flags, only: is_orbital_fixed
        use radial_status, only: radial_issue, positive_finite
        use ieee_arithmetic, only: ieee_is_finite
        use scf_iteration_state, only: orbital_self_consistency_errors
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        use scf_diagnostics, only: inner
        use scf_policy, only: correlation_phase
        use radial_dirac_workspace, only: trial_large_component,trial_small_component,trial_orbital_last_grid_index
        use radial_grid_state, only: radial_grid,radial_point_count
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        logical, optional, intent(in) :: recording
        real(real64), optional, intent(in) :: reference(:,:)
        logical :: report
        integer :: comparison_order_position
        integer , intent(in) :: update_order_count
        integer, optional, intent(out) :: phase_codes(:)
        integer , intent(in) :: target_orbital_index
        logical , intent(in) :: sort_by_consistency

        ! Local declarations
        integer  :: kindx(max_orbitals)
        integer :: fixed_orbital_count, target_kappa, same_kappa_count, working_order_position, candidate_orbital_index, &
            insertion_position, noncorrelation_orbital_count, comparison_orbital_index, orthogonalized_order_position, &
            orthogonalized_orbital_index, orthogonalized_kappa, combined_last_grid_index, reference_order_position, &
            reference_orbital_index, overlap_last_grid_index
        real(real64) :: eps, projection_overlap, orbital_norm_squared, signed_normalization
        real(real64) :: removed_tail
        type(radial_issue), intent(out) :: issue
        real(real64) :: before_norm, before_origin, energy

        real(real64) :: previous(radial_point_count,2),overlap
        real(real64), parameter :: ambiguity = sqrt(epsilon(1.0_real64))
        integer :: previous_last,phase
        logical :: continuous,ambiguous

        ! Codes are indexed by orbital ID, not position within the update prefix.
        if (present(phase_codes)) then
            phase_codes = 0
            if (maxval(orbital_update_order(:update_order_count))>size(phase_codes)) then
                issue = radial_issue("correlation_phase","short_phase_buffer",orbital=target_orbital_index)
                return
            end if
        end if
        report = .false.
        if (present(recording)) report = recording
        eps = 0.01_real64*working_tolerance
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

        ! Schmidt orthogonalize all orbitals of the same kappa
        ! The fixed orbitals are not changed

        do orthogonalized_order_position = fixed_orbital_count + 1, same_kappa_count
            orthogonalized_orbital_index = kindx(orthogonalized_order_position)

            orthogonalized_kappa = orbital_kappa(orthogonalized_orbital_index)

            combined_last_grid_index = orbitals%last_grid_index(orthogonalized_orbital_index)

            continuous = correlation_phase=="overlap".and.is_correlation_orbital(orthogonalized_orbital_index)
            if (continuous) then
                ! Damping swaps the target old column into the trial workspace
                ! on every rank. Other columns have not yet been projected.
                previous_last = combined_last_grid_index
                if (orthogonalized_orbital_index==target_orbital_index) previous_last = trial_orbital_last_grid_index
                if (previous_last<2.or.previous_last>radial_point_count) then
                    issue = radial_issue("correlation_phase","invalid_reference",orbital=orthogonalized_orbital_index)
                    return
                end if
                associate(n=>previous_last,k=>orthogonalized_orbital_index)
                    if (k==target_orbital_index) then
                        previous(:n,1) = trial_large_component(:n)
                        previous(:n,2) = trial_small_component(:n)
                    else
                        previous(:n,1) = orbitals%large_components(:n,k)
                        previous(:n,2) = orbitals%small_components(:n,k)
                    end if
                end associate
            end if
            if (report) then
                before_origin = orbitals%origin_parameters(orthogonalized_orbital_index)
                before_norm = integrate_weighted_radial_overlap(orthogonalized_orbital_index,orthogonalized_orbital_index,0)
            end if
            do reference_order_position = 1, orthogonalized_order_position - 1
                reference_orbital_index = kindx(reference_order_position)
                projection_overlap = integrate_weighted_radial_overlap(orthogonalized_orbital_index,reference_orbital_index,0)

                if (.not.ieee_is_finite(projection_overlap)) then
                    issue = radial_issue("orthogonalization","invalid_overlap",orbital=orthogonalized_orbital_index)
                    return
                end if
                if (report) write(*,'(4(a,i0),a,es25.17e3)') "SCF projection target=",target_orbital_index, &
                    " index=",orthogonalized_orbital_index," partner=",reference_orbital_index, &
                    " order=",reference_order_position," overlap=",projection_overlap
                ! Schmidt orthogonalise

                orbitals%origin_parameters(orthogonalized_orbital_index) = &
                    orbitals%origin_parameters(orthogonalized_orbital_index) - projection_overlap*orbitals%origin_parameters &
                    (reference_orbital_index)
                overlap_last_grid_index = max(orbitals%last_grid_index(orthogonalized_orbital_index), &
                    orbitals%last_grid_index(reference_orbital_index))
                combined_last_grid_index = max(combined_last_grid_index,orbitals%last_grid_index(reference_orbital_index))

                orbitals%large_components(:overlap_last_grid_index,orthogonalized_orbital_index) = &
                    orbitals%large_components(:overlap_last_grid_index,orthogonalized_orbital_index) - projection_overlap* &
                    orbitals%large_components(:overlap_last_grid_index,reference_orbital_index)
                orbitals%small_components(:overlap_last_grid_index,orthogonalized_orbital_index) = &
                    orbitals%small_components(:overlap_last_grid_index,orthogonalized_orbital_index) - projection_overlap* &
                    orbitals%small_components(:overlap_last_grid_index,reference_orbital_index)
            end do

            ! Normalise

            overlap_last_grid_index = combined_last_grid_index

            orbitals%last_grid_index(orthogonalized_orbital_index) = overlap_last_grid_index
            orbital_norm_squared = integrate_weighted_radial_overlap(orthogonalized_orbital_index,orthogonalized_orbital_index,0)
            if (.not.positive_finite(orbital_norm_squared)) then
                issue = radial_issue("orthogonalization","invalid_projected_norm",orbital=orthogonalized_orbital_index)
                return
            end if
            signed_normalization = 1.0_real64/sqrt(orbital_norm_squared)
            if (report) then
                if (positive_finite(before_norm)) then
                    write(*,'(a,i0,3(a,es25.17e3))') "SCF projected index=",orthogonalized_orbital_index, &
                        " norm_ratio=",sqrt(orbital_norm_squared)/sqrt(before_norm)," before_origin=",before_origin, &
                        " projected_origin=",orbitals%origin_parameters(orthogonalized_orbital_index)
                end if
            end if

            if (report.and.present(reference).and.orthogonalized_orbital_index==target_orbital_index) then
                block
                    real(real64) :: column(radial_point_count,2)
                    column = 0
                    column(:combined_last_grid_index,1) = orbitals%large_components(:combined_last_grid_index,target_orbital_index)
                    column(:combined_last_grid_index,2) = orbitals%small_components(:combined_last_grid_index,target_orbital_index)
                    write(*,'(a,i0,a,es25.17e3)') "SCF phase index=",target_orbital_index, &
                        " stage=before_sign overlap=",inner(radial_grid(:radial_point_count),reference,column)
                end block
            end if
            if (.not.continuous.and.orbitals%origin_parameters(orthogonalized_orbital_index)<0) &
                signed_normalization = -signed_normalization

            orbitals%origin_parameters(orthogonalized_orbital_index) = signed_normalization*orbitals%origin_parameters &
                (orthogonalized_orbital_index)
            orbitals%large_components(2:overlap_last_grid_index,orthogonalized_orbital_index) = &
                signed_normalization*orbitals%large_components(2:overlap_last_grid_index,orthogonalized_orbital_index)
            orbitals%small_components(2:overlap_last_grid_index,orthogonalized_orbital_index) = &
                signed_normalization*orbitals%small_components(2:overlap_last_grid_index,orthogonalized_orbital_index)

            associate(k=>orthogonalized_orbital_index, n=>overlap_last_grid_index)
                if (.not.ieee_is_finite(orbitals%origin_parameters(k)).or. &
                    .not.all(ieee_is_finite(orbitals%large_components(:n,k))).or. &
                    .not.all(ieee_is_finite(orbitals%small_components(:n,k)))) then
                    issue = radial_issue("orthogonalization","nonfinite_column",orbital=k)
                    return
                end if
            end associate
            ! Trim both components using the large-component threshold.

            removed_tail = 0
            overlap_last_grid_index = overlap_last_grid_index + 1
            do while (overlap_last_grid_index>1)
                overlap_last_grid_index = overlap_last_grid_index - 1
                if (abs(orbitals%large_components(overlap_last_grid_index,orthogonalized_orbital_index)) < eps) then
                    if (report.and.overlap_last_grid_index>1) then
                        associate(j=>overlap_last_grid_index,i=>orthogonalized_orbital_index)
                            removed_tail = removed_tail + 0.5_real64*(radial_grid(min(j+1,combined_last_grid_index))- &
                                radial_grid(j-1))*(orbitals%large_components(j,i)**2+orbitals%small_components(j,i)**2)
                        end associate
                    end if
                    orbitals%large_components(overlap_last_grid_index,orthogonalized_orbital_index) = 0.0_real64
                    orbitals%small_components(overlap_last_grid_index,orthogonalized_orbital_index) = 0.0_real64
                else
                    orbitals%last_grid_index(orthogonalized_orbital_index) = overlap_last_grid_index
                    exit
                end if
            end do
            if (overlap_last_grid_index<=1) then
                issue = radial_issue("orthogonalization","empty_tail",1,orthogonalized_orbital_index)
                return
            end if
            ! Decide on the final normalized and trimmed spinor. A negative
            ! sign is applied to the origin and both components as one unit.
            if (continuous) then
                associate(k=>orthogonalized_orbital_index,n=>overlap_last_grid_index)
                    overlap = previous_overlap(k,previous,previous_last)
                    if (.not.ieee_is_finite(overlap)) then
                        issue = radial_issue("correlation_phase","nonfinite_overlap",orbital=k)
                        return
                    end if
                    ambiguous = abs(overlap)<=ambiguity
                    phase = merge(-1,1,overlap<0)
                    if (ambiguous) phase = merge(-1,1,orbitals%origin_parameters(k)<0)
                    if (present(phase_codes)) phase_codes(k) = phase*merge(2,1,ambiguous)
                    if (report) write(*,'(2(a,i0),a,es25.17e3,a,l1,2(a,i0))') &
                        "SCF continuity target=",target_orbital_index," index=",k," overlap=",overlap, &
                        " ambiguous=",ambiguous," origin_sign=",merge(-1,1,orbitals%origin_parameters(k)<0)," sign=",phase
                    if (phase<0) then
                        signed_normalization = -signed_normalization
                        orbitals%origin_parameters(k) = -orbitals%origin_parameters(k)
                        orbitals%large_components(:n,k) = -orbitals%large_components(:n,k)
                        orbitals%small_components(:n,k) = -orbitals%small_components(:n,k)
                    end if
                end associate
            end if
            if (report) write(*,'(4(a,i0),2(a,es25.17e3))') "SCF trim target=",target_orbital_index, &
                " index=",orthogonalized_orbital_index," before=",combined_last_grid_index, &
                " after=",overlap_last_grid_index," renormalize=",signed_normalization," tail_probability=",removed_tail

        end do

        return
    end subroutine orthogonalize_same_kappa_orbitals
end module orthogonalize_same_kappa_orbitals_interface
