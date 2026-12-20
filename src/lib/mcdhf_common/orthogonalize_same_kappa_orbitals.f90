! Orthogonalize radial orbitals within a common Dirac kappa symmetry.
module orthogonalize_same_kappa_orbitals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: orthogonalize_same_kappa_orbitals
contains

    ! Gather the selected kappa from the first nw entries of orbital_update_order, with fixed orbitals first.
    ! When lsort is set, order varied non-correlation orbitals by increasing error/E**2 and correlation orbitals by error.
    ! Project each varied spinor against the earlier orbitals in the resulting order.
    subroutine orthogonalize_same_kappa_orbitals(update_order_count, target_orbital_index, sort_by_consistency, recording)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use atomic_calculation_state, only: working_tolerance
        use orbital_csf_basis, only: orbital_kappa, orbital_energy_parameters
        use scf_orbital_order, only: orbital_update_order
        use correlation_orbital_flags, only: is_correlation_orbital
        use fixed_orbital_flags, only: is_orbital_fixed
        use orbital_inversion_flags, only: suppress_radial_inversion
        use scf_iteration_state, only: orbital_self_consistency_errors
        use radial_wavefunctions, only: max_orbitals, orbitals => current_radial_orbitals
        use radial_grid_state, only: radial_grid
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        logical, optional, intent(in) :: recording
        logical :: report
        integer :: comparison_order_position
        integer , intent(in) :: update_order_count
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
        logical :: check
        check = .not.suppress_radial_inversion(target_orbital_index)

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

            do reference_order_position = 1, orthogonalized_order_position - 1
                reference_orbital_index = kindx(reference_order_position)
                projection_overlap = integrate_weighted_radial_overlap(orthogonalized_orbital_index,reference_orbital_index,0)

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
            signed_normalization = 1.0_real64/sqrt(orbital_norm_squared)

            if (orbitals%origin_parameters(orthogonalized_orbital_index) < 0.0_real64) signed_normalization = -signed_normalization

            orbitals%origin_parameters(orthogonalized_orbital_index) = signed_normalization*orbitals%origin_parameters &
                (orthogonalized_orbital_index)
            orbitals%large_components(2:overlap_last_grid_index,orthogonalized_orbital_index) = &
                signed_normalization*orbitals%large_components(2:overlap_last_grid_index,orthogonalized_orbital_index)
            orbitals%small_components(2:overlap_last_grid_index,orthogonalized_orbital_index) = &
                signed_normalization*orbitals%small_components(2:overlap_last_grid_index,orthogonalized_orbital_index)

            ! Trim both components using the large-component threshold.

            removed_tail = 0
            overlap_last_grid_index = overlap_last_grid_index + 1
            do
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
            if (report) write(*,'(4(a,i0),2(a,es25.17e3))') "SCF trim target=",target_orbital_index, &
                " index=",orthogonalized_orbital_index," before=",combined_last_grid_index, &
                " after=",overlap_last_grid_index," renormalize=",signed_normalization," tail_probability=",removed_tail

        end do

        return
    end subroutine orthogonalize_same_kappa_orbitals
end module orthogonalize_same_kappa_orbitals_interface
