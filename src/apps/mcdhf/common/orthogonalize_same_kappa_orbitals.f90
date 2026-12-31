module orthogonalize_same_kappa_orbitals_interface
    use grasp_parameters, only: max_orbitals
    use scf_orbital_order, only: orbital_update_order
    use radial_status, only: radial_issue
    use kappa_projection
    implicit none (type, external)
    private
    public :: orthogonalize_same_kappa_orbitals
contains
    ! Gather the selected kappa from the first nw entries of orbital_update_order, with fixed orbitals first.
    ! When lsort is set, order varied non-correlation orbitals by increasing error/E**2 and correlation orbitals by error.
    ! Project each varied spinor against the earlier orbitals in the resulting order.
    subroutine orthogonalize_same_kappa_orbitals(update_order_count, target_orbital_index, sort_by_consistency, &
        issue,phase_codes)
        integer, intent(in) :: update_order_count, target_orbital_index
        logical, intent(in) :: sort_by_consistency
        type(radial_issue), intent(out) :: issue
        integer :: kindx(max_orbitals),fixed_orbital_count,same_kappa_count
        integer :: orthogonalized_order_position,reference_order_position,reference_orbital_index
        type(projection) :: col
        integer, optional, intent(out) :: phase_codes(:)
        ! Codes are indexed by orbital ID, not position within the update prefix.
        if (present(phase_codes)) then
            phase_codes = 0
            if (maxval(orbital_update_order(:update_order_count))>size(phase_codes)) then
                issue = radial_issue("correlation_phase","short_phase_buffer",orbital=target_orbital_index)
                return
            end if
        end if

        call projection_order(update_order_count,target_orbital_index,sort_by_consistency,kindx, &
            fixed_orbital_count,same_kappa_count,issue)
        if (issue%stage/="") return
        do orthogonalized_order_position=fixed_orbital_count+1,same_kappa_count
            col%orbital=kindx(orthogonalized_order_position)
            call initialize_projection(col,target_orbital_index,issue)
            if (issue%stage/="") return
            do reference_order_position = 1, orthogonalized_order_position - 1
                reference_orbital_index = kindx(reference_order_position)
                call subtract_column(col,reference_orbital_index,issue)
                if (issue%stage/="") return
            end do
            call projection_norm(col,issue)
            if (issue%stage/="") return
            call normalize_column(col,issue)
            if (issue%stage/="") return
            call find_support(col,issue)
            if (issue%stage/="") return
            call trim_column(col)
            if (col%continuous) then
                call choose_phase(col,issue)
                if (issue%stage/="") return
                if (present(phase_codes)) phase_codes(col%orbital)=col%phase*merge(2,1,col%ambiguous)
                call orient_column(col)
            end if
        end do
    end subroutine
end module orthogonalize_same_kappa_orbitals_interface
