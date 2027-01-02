! The serial and distributed drivers own row assignment and file I/O.
! This module owns pair selection, ordered contraction and diagonal ownership.
module ci_hamiltonian_rows
    use iso_fortran_env, only: real64, int64, output_unit, error_unit
    use angular_screening, only: hamiltonian_element_cutoff, ci_angular_cutoff, require_finite
    use ci_assembly_counts, only: capture_counts, count_sum, channels, ci_row_counts
    use ci_shared
    use ci_row_output, only: measure_rows
    use rci_matrix_reuse, only: reuse_block, load_reuse_row, take_reused_element, copy_proven_prefix, &
        prepare_ranges, covered_until, merge_span
    use hamiltonian_correction_flags, only: include_normal_mass_shift, estimate_self_energy, include_specific_mass_shift, &
        include_transverse_interaction, include_vacuum_polarization
    use first_order_csf_cutoffs, only: use_first_order_csf_perturbation
    use rci_prerun_settings, only: prerun_one_body_weight_cutoff, prerun_two_body_weight_cutoff, prerun_stage, prerun_csf_count
    use scf_previous_eigenvectors, only: previous_csf_mixing_coefficients
    use selected_level_indices, only: active_level_count
    use orbital_csf_basis, only: csf_count, orbital_count
    use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, matrix_partner_indices, &
        block_stored_element_count, block_assembly_csf_count, block_matrix_element_cutoff
    use eigenstate_expansions, only: hamiltonian_energy_shift
    use angular_coefficient_buffer, only: allocate_angular_buffer, release_angular_buffer
    implicit none (type, external)
    private
    public :: classify_breit_core, start_block, assemble_row, finish_diagonal, account_row, finish_block

    type, public :: ci_block_assembly
        integer :: number, rank, ranks
        real(real64) :: inverse_mass
        integer(int64) :: nt=0, nv=0, nb=0, ncore=0
        integer(int64) :: pair_terms(channels)
        type(ci_row_counts) :: counts
    end type
contains
    subroutine classify_breit_core()
        use subshell_occupation_class, only: classify_subshell_occupation
        use breit_core_occupations, only: breit_core_orbital_occupations
        integer :: orbital, i

        if (.not.include_transverse_interaction) return
        do orbital=1,orbital_count
            do i=1,csf_count
                if (classify_subshell_occupation(orbital,i)<=0) exit
            end do
            breit_core_orbital_occupations(orbital) = merge(1,0,i>csf_count)
        end do
    end subroutine

    subroutine start_block(state,number,rank,ranks,inverse_mass)
        type(ci_block_assembly), intent(out) :: state
        integer, intent(in) :: number,rank,ranks
        real(real64), intent(in) :: inverse_mass
        integer :: level,i

        state%number = number
        state%rank = rank
        state%ranks = ranks
        state%inverse_mass = inverse_mass
        if (prerun_stage==2 .and. rank==0) then
            write(output_unit,'(a)') "Prerun level  CSF  Mixing coefficient"
            do level=1,active_level_count
                do i=1,csf_count
                    write(output_unit,'(1x,i0,1x,i0,1x,es0.16e3)') level,i,previous_csf_mixing_coefficients(i+(level-1)*csf_count)
                end do
            end do
        end if
        call allocate_angular_buffer()
        allocate(hamiltonian_values(csf_count),matrix_partner_indices(csf_count))
    end subroutine

    subroutine select_interactions(bra,ket,coulomb,breit)
        integer, intent(in) :: bra,ket
        logical, intent(out) :: coulomb,breit
        integer :: level
        integer(int64) :: offset
        real(real64) :: product

        select case (prerun_stage)
        case (1)
            coulomb = bra<=prerun_csf_count .or. bra==ket
            breit = .false.
        case (2)
            coulomb = bra==ket
            breit = bra==ket
            do level=1,active_level_count
                offset = int(level-1,int64)*csf_count
                product = abs(previous_csf_mixing_coefficients(bra+offset)*previous_csf_mixing_coefficients(ket+offset))
                if (product>prerun_one_body_weight_cutoff) coulomb = .true.
                if (product>prerun_two_body_weight_cutoff) breit = .true.
            end do
        case default
            coulomb = .true.
            breit = .true.
        end select
        breit = breit .and. include_transverse_interaction
    end subroutine

    ! A lookup can permute its arguments. Use distinct local indices even
    ! for a diagonal, and preserve that permutation for the following lookups.
    subroutine contract_t(state,bra,ket,a,b,weight,element)
        use one_electron_integral_interface, only: one_electron_integral
        use kinetic_energy_integral_interface, only: kinetic_energy_integral
        use calculate_vacuum_polarization_integral_interface, only: calculate_vacuum_polarization_integral
        type(ci_block_assembly), intent(inout) :: state
        integer, intent(in) :: bra,ket,a,b
        real(real64), intent(in) :: weight
        real(real64), intent(inout) :: element
        integer :: left,right
        real(real64) :: radial

        call require_finite(weight,"CI T",state%number,bra,ket)
        if (abs(weight)<=ci_angular_cutoff) return
        if (state%nt==huge(0_int64)) error stop "CI count overflow"
        state%nt = state%nt+1_int64
        if (measure_rows.or.write_pairs) state%pair_terms(1) = state%pair_terms(1)+1_int64
        if (write_terms) call ci_store_term(1,ket,[a,b,0,0,0,9],weight)
        left = a
        right = b
        call one_electron_integral(left,right,radial)
        element = element+radial*weight
        if (include_normal_mass_shift) then
            call kinetic_energy_integral(left,right,radial)
            element = element+radial*state%inverse_mass*weight
        end if
        if (include_vacuum_polarization) then
            call calculate_vacuum_polarization_integral(left,right,radial)
            element = element+radial*weight
        end if
    end subroutine

    ! Each V contributes SMS first, with the ordered labels as emitted.
    ! Slater lookup may subsequently canonicalize a private copy.
    subroutine contract_v(state,bra,ket,label,weight,element)
        use calculate_vinti_integral_interface, only: calculate_vinti_integral
        use lookup_slater_integral_interface, only: lookup_slater_integral
        type(ci_block_assembly), intent(inout) :: state
        integer, intent(in) :: bra,ket,label(5)
        real(real64), intent(in) :: weight
        real(real64), intent(inout) :: element
        integer :: a,b,c,d
        real(real64) :: first,second,radial

        call require_finite(weight,"CI V",state%number,bra,ket)
        if (abs(weight)<=ci_angular_cutoff) return
        if (state%nv==huge(0_int64)) error stop "CI count overflow"
        state%nv = state%nv+1_int64
        if (measure_rows.or.write_pairs) state%pair_terms(2) = state%pair_terms(2)+1_int64
        if (write_terms) call ci_store_term(2,ket,[label,0],weight)
        a = label(1)
        b = label(2)
        c = label(3)
        d = label(4)
        if (include_specific_mass_shift .and. label(5)==1) then
            if (measure_rows.or.write_pairs) state%pair_terms(3) = state%pair_terms(3)+1_int64
            call calculate_vinti_integral(a,c,first)
            call calculate_vinti_integral(b,d,second)
            element = element-first*second*state%inverse_mass*weight
        end if
        call lookup_slater_integral(a,b,c,d,label(5),radial)
        element = element+radial*weight
    end subroutine

    subroutine contract_breit(state,bra,ket,label,weight,element,shift)
        use breit_radial_integral_1_interface, only: breit_radial_integral_1
        use breit_radial_integral_2_interface, only: breit_radial_integral_2
        use breit_radial_integral_3_interface, only: breit_radial_integral_3
        use breit_radial_integral_4_interface, only: breit_radial_integral_4
        use breit_radial_integral_5_interface, only: breit_radial_integral_5
        use breit_radial_integral_6_interface, only: breit_radial_integral_6
        type(ci_block_assembly), intent(inout) :: state
        integer, intent(in) :: bra,ket,label(6)
        real(real64), intent(in) :: weight
        real(real64), intent(inout) :: element,shift
        integer :: channel
        real(real64) :: radial,contribution

        call require_finite(weight,"CI Breit",state%number,bra,ket)
        if (abs(weight)<=ci_angular_cutoff) return
        if (state%nb==huge(0_int64)) error stop "CI count overflow"
        state%nb = state%nb+1_int64
        if (write_terms) call ci_store_term(4,ket,label,weight)
        if (label(6)<-6 .or. label(6)>6 .or. label(6)==0) error stop "Invalid signed Breit type"
        if (measure_rows.or.write_pairs) then
            channel = 3+abs(label(6))+merge(6,0,label(6)<0)
            state%pair_terms(channel) = state%pair_terms(channel)+1_int64
        end if
        associate(a=>label(1),b=>label(2),c=>label(3),d=>label(4),k=>label(5))
            select case(abs(label(6)))
            case(1)
                call breit_radial_integral_1(a,b,c,d,k,radial)
            case(2)
                call breit_radial_integral_2(a,b,c,d,k,radial)
            case(3)
                call breit_radial_integral_3(a,b,c,d,k,radial)
            case(4)
                call breit_radial_integral_4(a,b,c,d,k,radial)
            case(5)
                call breit_radial_integral_5(a,b,c,d,k,radial)
            case(6)
                call breit_radial_integral_6(a,b,c,d,k,radial)
            end select
        end associate
        contribution = weight*radial
        if (label(6)>0) then
            element = element+contribution
        else
            if (bra/=1 .or. ket/=1) error stop "Closed-shell Breit shift outside first diagonal"
            if (state%ncore==huge(0_int64)) error stop "CI count overflow"
            state%ncore = state%ncore+1_int64
            shift = shift+contribution
            call require_finite(shift,"CI closed-shell Breit",state%number,bra,ket)
        end if
    end subroutine

    subroutine direct_pair(state,bra,ket,element,shift)
        use grasp_parameters, only: max_orbitals
        use csf_quantum_queries, only: csf_occupation
        use csf_pair_quantum_numbers, only: prepare_csf_pair_quantum_numbers
        use two_electron_interactions, only: append_closed_terms
        use coulomb_terms, only: pair_terms
        use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        use accumulate_closed_shell_breit_interface, only: accumulate_closed_shell_breit
        type(ci_block_assembly), intent(inout) :: state
        integer, intent(in) :: bra,ket
        real(real64), intent(out) :: element
        real(real64), intent(inout) :: shift
        real(real64) :: shells(max_orbitals)
        integer :: a,b,i,n
        type(cached_term), pointer :: terms(:)
        type(pair_terms) :: closed
        logical :: coulomb,breit

        element = 0.0_real64
        if (measure_rows.or.write_pairs) state%pair_terms = 0
        call select_interactions(bra,ket,coulomb,breit)
        if (coulomb) then
            n=-2
            if (.not.(import_scalar.and.bra==ket)) n=fetch_terms(1,ket,terms)
            if (n>=0) then
                do i=1,n
                    a=terms(i)%labels(1)
                    b=terms(i)%labels(2)
                    if (import_scalar) then
                        if (csf_occupation(a,bra)<csf_occupation(a,ket)) then
                            a=terms(i)%labels(2)
                            b=terms(i)%labels(1)
                        end if
                        if (csf_occupation(a,bra)-csf_occupation(a,ket)/=1 .or. &
                            csf_occupation(b,ket)-csf_occupation(b,bra)/=1) error stop "CI T orientation mismatch"
                    end if
                    call contract_t(state,bra,ket,a,b,terms(i)%weight,element)
                end do
            else
                generated(1)=generated(1)+1
                call calculate_one_electron_scalar_coefficients(bra,ket,a,b,shells)
                if (a/=0) then
                    if (a==b) then
                        do i=1,orbital_count
                            call contract_t(state,bra,ket,i,i,shells(i),element)
                        end do
                    else
                        call contract_t(state,bra,ket,a,b,shells(1),element)
                    end if
                end if
            end if
            n=fetch_terms(2,ket,terms)
            if (n==-2.and.bra/=ket) then
                if (fetch_terms(8,ket,terms)==1) then
                    a=terms(1)%labels(1)
                    b=terms(1)%labels(3)
                    if (csf_occupation(a,bra)<csf_occupation(a,ket)) then
                        a=terms(1)%labels(3)
                        b=terms(1)%labels(1)
                    end if
                    if (csf_occupation(a,bra)-csf_occupation(a,ket)==2.and. &
                        csf_occupation(b,ket)-csf_occupation(b,bra)==2) then
                        call contract_v(state,bra,ket,[a,a,b,b,terms(1)%labels(5)],terms(1)%weight,element)
                        singleton_v=singleton_v+1
                        n=0
                    end if
                end if
            end if
            angular_coefficient_count = 0
            if (n>=0) then
                do i=1,n
                    call contract_v(state,bra,ket,terms(i)%labels(1:5),terms(i)%weight,element)
                end do
                ! MCDHF leaves the final core/core and peel/core sum to CI.
                if (indexed_column.and.bra==ket) then
                    call prepare_csf_pair_quantum_numbers(bra,ket)
                    closed=pair_terms(1,bra,ket,0)
                    call append_closed_terms(closed,calculate_closed_shell_mcp)
                    angular_coefficient_count=closed%count
                end if
            else
                generated(2)=generated(2)+1
                call calculate_two_electron_angular_coefficients(bra,ket,calculate_closed_shell_mcp,1,1)
            end if
            do i=1,angular_coefficient_count
                call contract_v(state,bra,ket,angular_coefficient_labels(1:5,i),angular_coefficients(i),element)
            end do
        end if
        if (breit) then
            angular_coefficient_count = 0
            n=fetch_terms(4,ket,terms)
            if (n>=0) then
                do i=1,n
                    call contract_breit(state,bra,ket,terms(i)%labels,terms(i)%weight,element,shift)
                end do
            else
                generated(3)=generated(3)+1
                call calculate_two_electron_angular_coefficients(bra,ket,accumulate_closed_shell_breit,1,2)
            end if
            do i=1,angular_coefficient_count
                call contract_breit(state,bra,ket,angular_coefficient_labels(:,i),angular_coefficients(i),element,shift)
            end do
        end if
        call require_finite(element,"CI matrix",state%number,bra,ket)
    end subroutine

    subroutine assemble_row(state,bra,cutoff,cache,self_energies,shift,entries)
        type(ci_block_assembly), intent(inout) :: state
        integer, intent(in) :: bra,cutoff
        type(reuse_block), intent(inout) :: cache
        real(real64), intent(in) :: self_energies(*)
        real(real64), intent(inout) :: shift
        integer, intent(out) :: entries
        type(cached_action),pointer :: actions(:)
        integer,pointer :: pair_map(:)
        integer :: ket,prefix,cursor,limit,last,event,through,primary_end
        integer(int64) :: next,prior(6),term_counts(4),before(9)
        logical :: dependent
        logical :: available,diagonal_reused,kept,eligible
        real(real64) :: element

        term_counts=[state%nt,state%nv,state%nb,state%ncore]
        before=[cache%visits,cache%spans,cache%from_pairs,cache%mapped_hits,cache%flipped,cache%direct, &
            cache%covered_zeros,cache%diagonal,direct_pairs]
        prior=[cache%reused,cache%calculated,cache%merged,cache%skipped,cache%reversed,skipped_pairs]
        if (measure_rows) state%counts = ci_row_counts()
        entries = 0
        diagonal_reused = .false.
        available = load_reuse_row(cache,bra)
        prefix=0
        if (available.and..not.cache%pairwise) then
            if (cache%prefix<csf_count) call prepare_ranges(cache%matrix_ranges,cache%source_row,state%ranks,1,shared_rows)
            call copy_proven_prefix(cache,prefix,entries,matrix_partner_indices,hamiltonian_values)
            call open_shared_row(state%number,bra,csf_count,prefix,actions,pair_map,cache%source_row)
        else
            call open_shared_row(state%number,bra,csf_count,prefix,actions,pair_map)
        end if
        if (associated(pair_map).and.associated(actions).and..not.cache%pairwise) &
            call prepare_ranges(cache%pair_ranges,pair_map,state%ranks,2,.true.)
        diagonal_reused=prefix==bra
        do
            cursor=1
            limit=0
            if (associated(actions)) limit=size(actions)
            next=int(prefix,int64)+1
            through=prefix
            do while(next<=bra)
                ket=int(next)
                if (use_first_order_csf_perturbation.and.ket>cutoff.and.ket/=bra) then
                    next=next+1
                    cycle
                end if
                ! Merge only directed matrix spans. The cursor consumes all
                ! stored entries in the span, including its diagonal if present.
                if (available.and..not.cache%pairwise.and.allocated(cache%matrix_ranges%maxima)) then
                    last=covered_until(cache%matrix_ranges,cache%source_row,ket,bra)
                    if (last>=ket) then
                        call merge_span(cache,ket,last,entries,matrix_partner_indices,hamiltonian_values)
                        diagonal_reused=last==bra
                        next=int(last,int64)+1
                        cycle
                    end if
                end if
                next=int(ket,int64)+1
                if (cache%trace) cache%visits=cache%visits+1
                if (available) then
                    if (cache%trace.and.cache%source_row(ket)>cache%source_row(bra)) cache%flipped=cache%flipped+1
                    if (take_reused_element(cache,ket,entries,matrix_partner_indices,hamiltonian_values)) then
                        if (ket==bra) diagonal_reused=.true.
                        cycle
                    end if
                else if (associated(pair_map).and.cache%trace) then
                    if (pair_map(ket)>pair_map(bra)) cache%flipped=cache%flipped+1
                end if
                if (limit>0) then
                    eligible=.true.
                    if (associated(pair_map)) then
                        eligible=pair_map(ket)>0.and.pair_map(ket)<=pair_map(bra)
                    end if
                    if (eligible) then
                        do while (cursor<=limit)
                            if (abs(actions(cursor)%column)>=ket) exit
                            cursor=cursor+1
                        end do
                        if (cursor>limit) error stop "CI invariant cursor exhausted"
                        event=abs(actions(cursor)%column)
                        primary_end=bra
                        if (available) then
                            primary_end=ket
                            if (allocated(cache%matrix_ranges%gap_end)) primary_end=cache%matrix_ranges%gap_end(ket)
                        end if
                        if (.not.cache%pairwise.and.event>ket.and.primary_end>ket) then
                            if (through<ket) then
                                through=bra
                                if (associated(pair_map)) through=covered_until(cache%pair_ranges,pair_map,ket,bra)
                            end if
                            ! A source gap proves zero only up to the next
                            ! new or reversed target column, never across it.
                            last=min(event-1,through,primary_end)
                            skipped_pairs=skipped_pairs+(last-ket+1)
                            cache%covered_zeros=cache%covered_zeros+(last-ket+1)
                            cache%from_pairs=cache%from_pairs+(last-ket+1)
                            if (associated(pair_map)) cache%mapped_hits=cache%mapped_hits+(last-ket+1)
                            next=int(last,int64)+1
                            cycle
                        end if
                        if (actions(cursor)%column/=-ket) then
                            if (actions(cursor)%column==ket) then
                                entries=entries+1
                                matrix_partner_indices(entries)=ket
                                hamiltonian_values(entries)=actions(cursor)%value
                            else
                                cache%covered_zeros=cache%covered_zeros+1
                            end if
                            skipped_pairs=skipped_pairs+1
                            cache%from_pairs=cache%from_pairs+1
                            if (associated(pair_map)) cache%mapped_hits=cache%mapped_hits+1
                            cycle
                        end if
                    end if
                end if
                if (cache%trace) then
                    cache%direct=cache%direct+1
                    if (ket==bra) cache%diagonal=cache%diagonal+1
                end if
                direct_pairs=direct_pairs+1
                if (cache%report) cache%calculated = cache%calculated+1
                call direct_pair(state,bra,ket,element,shift)
                kept = ket==bra .or. abs(element)>hamiltonian_element_cutoff
                if (measure_rows) call state%counts%record_pair(state%pair_terms,ket==bra,kept,abs(element)>0.0_real64)
                if (write_pairs) then
                    dependent=ket==bra.or.state%pair_terms(1)>0.or.state%pair_terms(3)>0.or.any(state%pair_terms(10:)>0)
                    if (dependent) then
                        call ci_store_pair(-ket,0.0_real64)
                    else if (kept) then
                        call ci_store_pair(ket,element)
                    end if
                end if
                if (kept) then
                    entries = entries+1
                    hamiltonian_values(entries) = element
                    matrix_partner_indices(entries) = ket
                end if
            end do

            if (.not.available) exit
            if (cache%next_entry==size(cache%entries)+1) exit
            ! No source may keep a partial sum. The first Breit diagonal is
            ! always direct, so no separate energy shift has been accumulated.
            cache%reused=prior(1)
            cache%calculated=prior(2)
            cache%merged=prior(3)
            cache%skipped=prior(4)
            cache%reversed=prior(5)
            skipped_pairs=prior(6)
            cache%visits=before(1)
            cache%spans=before(2)
            cache%from_pairs=before(3)
            cache%mapped_hits=before(4)
            cache%flipped=before(5)
            cache%direct=before(6)
            cache%covered_zeros=before(7)
            cache%diagonal=before(8)
            direct_pairs=before(9)
            cache%retries=cache%retries+1
            nullify(actions,pair_map)
            state%nt=term_counts(1)
            state%nv=term_counts(2)
            state%nb=term_counts(3)
            state%ncore=term_counts(4)
            call suppress_shared_terms()
            if (measure_rows) state%counts=ci_row_counts()
            available=.false.
            diagonal_reused=.false.
            prefix=0
            entries=0
        end do
        if (write_pairs.or.write_terms) call ci_store_end_row(state%number,bra)
        call finish_diagonal(state%number,bra,entries,diagonal_reused,self_energies(bra))
    end subroutine

    subroutine finish_diagonal(block,bra,entries,diagonal_reused,self_energy)
        integer, intent(in) :: block,bra,entries
        logical, intent(in) :: diagonal_reused
        real(real64), intent(in) :: self_energy

        ! The loop visits strictly increasing partners. Even a screened
        ! reused pair cannot stand in for a missing final diagonal.
        if (entries<1 .or. entries>bra) error stop "Invalid CI row length"
        if (matrix_partner_indices(entries)/=bra) error stop "Missing CI diagonal"
        if (entries>1) then
            if (matrix_partner_indices(entries-1)>=bra) error stop "Repeated CI diagonal"
        end if
        if (estimate_self_energy .and. .not.diagonal_reused) &
            hamiltonian_values(entries) = hamiltonian_values(entries)+self_energy
        call require_finite(hamiltonian_values(entries),"CI diagonal",block,bra,bra)
    end subroutine

    subroutine account_row(state,bra,entries)
        type(ci_block_assembly), intent(in) :: state
        integer, intent(in) :: bra,entries

        ! The common Breit shift stays separate through the diagonal reduction.
        hamiltonian_energy_shift = hamiltonian_energy_shift+hamiltonian_values(entries)
        stored_matrix_element_count = count_sum(stored_matrix_element_count,int(entries,int64))
        if (measure_rows) call state%counts%write_row(error_unit,state%number,state%rank,state%ranks,bra,entries)
    end subroutine

    subroutine finish_block(state)
        type(ci_block_assembly), intent(in) :: state

        call release_angular_buffer()
        deallocate(hamiltonian_values,matrix_partner_indices)
        block_matrix_element_cutoff = hamiltonian_element_cutoff
        call capture_counts(state%rank,state%ranks,stored_matrix_element_count,state%nt,state%nv,state%nb,state%ncore)
        block_stored_element_count = stored_matrix_element_count
        block_assembly_csf_count = csf_count
    end subroutine
end module ci_hamiltonian_rows
