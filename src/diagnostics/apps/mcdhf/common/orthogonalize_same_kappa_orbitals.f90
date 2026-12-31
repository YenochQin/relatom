module orthogonalize_same_kappa_orbitals_interface
    use grasp_parameters, only: max_orbitals
    use radial_status, only: radial_issue
    use kappa_projection
    use iso_fortran_env, only: real64
    use scf_diagnostics, only: inner
    use radial_status, only: positive_finite
    use radial_grid_state, only: radial_grid,radial_point_count
    use scf_orbital_order, only: orbital_update_order
    use radial_wavefunctions, only: orbitals=>current_radial_orbitals
    use weighted_radial_overlap, only: integrate_weighted_radial_overlap
    implicit none (type, external)
    private
    public :: orthogonalize_same_kappa_orbitals
contains
    ! Gather the selected kappa from the first nw entries of orbital_update_order, with fixed orbitals first.
    ! When lsort is set, order varied non-correlation orbitals by increasing error/E**2 and correlation orbitals by error.
    ! Project each varied spinor against the earlier orbitals in the resulting order.
    subroutine orthogonalize_same_kappa_orbitals(update_order_count, target_orbital_index, sort_by_consistency, &
        issue, recording, reference, phase_codes)
        integer, intent(in) :: update_order_count, target_orbital_index
        logical, intent(in) :: sort_by_consistency
        type(radial_issue), intent(out) :: issue
        integer :: kindx(max_orbitals),fixed_orbital_count,same_kappa_count
        integer :: orthogonalized_order_position,reference_order_position,reference_orbital_index
        type(projection) :: col
        logical, optional, intent(in) :: recording
        real(real64), optional, intent(in) :: reference(:,:)
        logical :: report
        integer, optional, intent(out) :: phase_codes(:)
        real(real64) :: before_norm,before_origin,removed_tail,renormalize
        integer :: pos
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

        call projection_order(update_order_count,target_orbital_index,sort_by_consistency,kindx, &
            fixed_orbital_count,same_kappa_count,issue)
        if (issue%stage/="") return
        do orthogonalized_order_position=fixed_orbital_count+1,same_kappa_count
            col%orbital=kindx(orthogonalized_order_position)
            call initialize_projection(col,target_orbital_index,issue)
            if (issue%stage/="") return
            if (report) then
                before_origin = orbitals%origin_parameters(col%orbital)
                before_norm = integrate_weighted_radial_overlap(col%orbital,col%orbital,0)
            end if
            do reference_order_position = 1, orthogonalized_order_position - 1
                reference_orbital_index = kindx(reference_order_position)
                call subtract_column(col,reference_orbital_index,issue)
                if (issue%stage/="") return
                if (report) write(*,'(4(a,i0),a,es25.17e3)') "SCF projection target=",target_orbital_index, &
                    " index=",col%orbital," partner=",reference_orbital_index, &
                    " order=",reference_order_position," overlap=",col%overlap
            end do
            call projection_norm(col,issue)
            if (issue%stage/="") return
            if (report) then
                if (positive_finite(before_norm)) then
                    write(*,'(a,i0,3(a,es25.17e3))') "SCF projected index=",col%orbital, &
                        " norm_ratio=",sqrt(col%norm_squared)/sqrt(before_norm)," before_origin=",before_origin, &
                        " projected_origin=",orbitals%origin_parameters(col%orbital)
                end if
            end if

            if (report.and.present(reference).and.col%orbital==target_orbital_index) then
                block
                    real(real64) :: column(radial_point_count,2)
                    column = 0
                    column(:col%support,1) = orbitals%large_components(:col%support,target_orbital_index)
                    column(:col%support,2) = orbitals%small_components(:col%support,target_orbital_index)
                    write(*,'(a,i0,a,es25.17e3)') "SCF phase index=",target_orbital_index, &
                        " stage=before_sign overlap=",inner(radial_grid(:radial_point_count),reference,column)
                end block
            end if
            call normalize_column(col,issue)
            if (issue%stage/="") return
            renormalize=col%normalization
            call find_support(col,issue)
            if (issue%stage/="") return
            removed_tail=0
            if (report) then
                do pos=col%support,col%last+1,-1
                        associate(j=>pos,i=>col%orbital)
                            removed_tail = removed_tail + 0.5_real64*(radial_grid(min(j+1,col%support))- &
                                radial_grid(j-1))*(orbitals%large_components(j,i)**2+orbitals%small_components(j,i)**2)
                        end associate
                end do
            end if
            call trim_column(col)
            if (col%continuous) then
                call choose_phase(col,issue)
                if (issue%stage/="") return
                associate(k=>col%orbital)
                    if (present(phase_codes)) phase_codes(k) = col%phase*merge(2,1,col%ambiguous)
                    if (report) write(*,'(2(a,i0),a,es25.17e3,a,l1,2(a,i0))') &
                        "SCF continuity target=",target_orbital_index," index=",k," overlap=",col%overlap, &
                        " ambiguous=",col%ambiguous," origin_sign=",merge(-1,1,orbitals%origin_parameters(k)<0)," sign=",col%phase
                end associate
                if (col%phase<0) renormalize=-renormalize
                call orient_column(col)
            end if
            if (report) write(*,'(4(a,i0),2(a,es25.17e3))') "SCF trim target=",target_orbital_index, &
                " index=",col%orbital," before=",col%support, &
                " after=",col%last," renormalize=",renormalize," tail_probability=",removed_tail
        end do
    end subroutine
end module orthogonalize_same_kappa_orbitals_interface
