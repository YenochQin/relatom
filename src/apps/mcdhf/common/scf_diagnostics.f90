! Read-only sweep diagnostics. The old orbitals and root history belong to
! one invocation of the SCF loop and are held only by the reporting rank.
module scf_diagnostics
    use iso_fortran_env, only: real64, output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use radial_status, only: positive_finite
    use scf_stopping, only: energy_label, energy_passed, energy_scale
    use scf_damping_control, only: norm_history
    use scf_policy, only: stopping_mode
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels, orbital_kappa
    use fixed_orbital_flags, only: is_orbital_fixed
    use radial_grid_state, only: radial_point_count, radial_grid
    use radial_wavefunctions, only: radial_orbital_set, orbitals => current_radial_orbitals
    use scf_iteration_state, only: orbital_occupation_weights, orbital_self_consistency_errors, radial_solution_methods
    use atomic_calculation_state, only: requested_level_indices, working_tolerance
    use scf_iteration_state, only: level_average_weights
    use eol_level_blocks, only: level_block_indices
    use block_mean_energies, only: mean_energy_by_block
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use scf_damping_factors, only: mixing_damping_factors
    implicit none (type, external)
    private
    public :: local_hamiltonian_square,inner
    public :: sweep_trace, spinor_change, report_block_residuals, extension_probability

    type :: sweep_trace
        type(radial_orbital_set) :: previous
        real(real64), allocatable :: energies(:)
        real(real64) :: previous_average = 0, max_trial = 0, max_projected = 0
        integer :: iteration = 0, update = 0, attempt = 0
        logical :: extra = .false., samples = .false.
        real(real64), allocatable :: before_update(:,:)
        type(norm_history), allocatable :: norms(:)
        real(real64) :: old_origin
        real(real64) :: prior_weight = 0, prior_change = 0
    contains
        procedure :: start => start_sweep
        procedure :: begin_update
        procedure :: raw_trial
        procedure :: stage
        procedure :: gram
        procedure :: trial => report_trial
        procedure :: finish => report_sweep
        procedure :: levels => report_levels
    end type
contains
    subroutine start_sweep(self,iteration)
        class(sweep_trace), intent(inout) :: self
        integer, intent(in) :: iteration

        self%iteration = iteration
        self%update = 0
        self%extra = .false.
        self%previous = orbitals
        self%max_trial = 0
        self%max_projected = 0
    end subroutine

    ! The diagnostic norm uses a local trapezoid rule in r. Form the
    ! difference directly and treat samples beyond each valid tail as zero.
    pure real(real64) function inner(grid,x,y) result(value)
        real(real64), intent(in) :: grid(:), x(:,:), y(:,:)
        integer :: i
        real(real64) :: previous, current

        value = 0
        previous = dot_product(x(1,:),y(1,:))
        do i=2,size(grid)
            current = dot_product(x(i,:),y(i,:))
            value = value + (grid(i)-grid(i-1))*(0.5_real64*previous+0.5_real64*current)
            previous = current
        end do
    end function

    pure subroutine spinor_change(grid,x,y,change,peak,phase)
        real(real64), intent(in) :: grid(:), x(:,:), y(:,:)
        real(real64), intent(out) :: change, peak
        integer, intent(out) :: phase
        real(real64) :: difference(size(grid),2)

        phase = merge(-1,1,inner(grid,x,y)<0)
        difference = phase*y-x
        peak = maxval(abs(difference(:,1))+abs(difference(:,2)))
        change = sqrt(inner(grid,difference,difference))
    end subroutine

    subroutine copy_spinor(set,index,spinor)
        type(radial_orbital_set), intent(in) :: set
        integer, intent(in) :: index
        real(real64), intent(out) :: spinor(:,:)
        integer :: last

        last = set%last_grid_index(index)
        spinor = 0
        spinor(:last,1) = set%large_components(:last,index)
        spinor(:last,2) = set%small_components(:last,index)
    end subroutine

    ! Hold all other same-kappa directions fixed. Project both copies in
    ! the same diagnostic metric so quadrature mismatch alone gives no step.
    ! A negative result marks an unresolved projection, never convergence.
    real(real64) function projected_change(index,grid,old,trial) result(change)
        integer, intent(in) :: index
        real(real64), intent(in) :: grid(:),old(:,:),trial(:,:)
        real(real64), allocatable :: basis(:,:,:)
        real(real64) :: x(size(grid),2), y(size(grid),2), length, peak
        integer :: count_basis, j, k, pass, phase

        change = -1
        allocate(basis(size(grid),2,count(orbital_kappa(:orbital_count)==orbital_kappa(index))-1))
        count_basis = 0
        x = old
        y = trial
        do j=1,orbital_count
            if (j==index .or. orbital_kappa(j)/=orbital_kappa(index)) cycle
            count_basis = count_basis+1
            associate (v => basis(:,:,count_basis))
                call copy_spinor(orbitals,j,v)
                do pass=1,2
                    do k=1,count_basis-1
                        v = v-inner(grid,v,basis(:,:,k))*basis(:,:,k)
                    end do
                end do
                length = inner(grid,v,v)
                if (length <= epsilon(length)) return
                v = v/sqrt(length)
                x = x-inner(grid,x,v)*v
                y = y-inner(grid,y,v)*v
            end associate
        end do
        length = inner(grid,x,x)
        if (length <= epsilon(length)) return
        x = x/sqrt(length)
        length = inner(grid,y,y)
        if (length <= epsilon(length)) return
        y = y/sqrt(length)
        if (abs(inner(grid,x,y)) <= epsilon(length)) return
        call spinor_change(grid,x,y,change,peak,phase)
    end function

    subroutine begin_update(self,index)
        use scf_damping_factors, only: orbital_damping_factors
        use orbital_csf_basis, only: previous_orbital_energy_changes
        class(sweep_trace), intent(inout) :: self
        integer, intent(in) :: index

        self%update = self%update+1
        self%attempt = 0
        self%old_origin = orbitals%origin_parameters(index)
        self%prior_weight = orbital_damping_factors(index)
        self%prior_change = previous_orbital_energy_changes(index)
        write(output_unit,'(3(a,i0),a,l1)') "SCF update iter=",self%iteration," update=",self%update, &
            " index=",index," extra=",self%extra
    end subroutine

    ! Preserve the production sign and common support. The two signed
    ! contributions must be evaluated at the same point as the raw peak.
    subroutine raw_trial(self,index,norm,match)
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_small_component
        class(sweep_trace), intent(inout) :: self
        integer, intent(in) :: index,match
        real(real64), intent(in) :: norm
        integer :: last,j
        real(real64) :: old(2),candidate(2),delta(2),scale(2),shape(2)

        if (.not.allocated(self%before_update)) allocate(self%before_update(radial_point_count,2))
        call copy_spinor(orbitals,index,self%before_update)
        last = min(orbitals%last_grid_index(index),trial_orbital_last_grid_index)
        j = maxloc(abs(trial_large_component(:last)-self%before_update(:last,1)) + &
            abs(trial_small_component(:last)-self%before_update(:last,2)),dim=1)
        old = self%before_update(j,:)
        candidate = [trial_large_component(j),trial_small_component(j)]
        if (self%samples) then
            block
                integer :: point
                do point=1,trial_orbital_last_grid_index
                    write(output_unit,'(5(a,i0),4(a,es25.17e3))') "SCF sample iter=",self%iteration," update=",self%update, &
                        " attempt=",self%attempt," index=",index," point=",point," old_p=",self%before_update(point,1), &
                        " old_q=",self%before_update(point,2)," raw_p=",trial_large_component(point), &
                        " raw_q=",trial_small_component(point)
                end do
            end block
        end if
        delta = candidate-old
        scale = (norm-1)*old
        shape = norm*(candidate/norm-old)
        write(output_unit,'(8(a,i0),10(a,es25.17e3))') "SCF raw iter=",self%iteration," update=",self%update, &
            " attempt=",self%attempt," index=",index," method=",radial_solution_methods(index)," match=",match, &
            " common_last=",last," point=",j," r=",radial_grid(j)," q=",orbital_occupation_weights(index), &
            " norm=",norm," dp=",delta(1)," dq=",delta(2)," scale_p=",scale(1)," scale_q=",scale(2), &
            " shape_p=",shape(1)," shape_q=",shape(2)," error=",orbital_self_consistency_errors(index)
    end subroutine

    ! Production overlap uses a shared integration workspace. Restore it
    ! before returning to the orbital solver, even when the group is tiny.
    subroutine gram(self,index,name)
        use radial_quadrature_workspace, only: radial_workspace_a,integration_last_index
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        class(sweep_trace), intent(in) :: self
        integer, intent(in) :: index
        character(*), intent(in) :: name
        integer :: i,j,saved_last
        real(real64) :: saved(size(radial_workspace_a)),production,gram_error
        real(real64) :: x(radial_point_count,2),y(radial_point_count,2)

        gram_error = 0
        saved_last = integration_last_index
        saved = radial_workspace_a
        do i=1,orbital_count
            if (orbital_kappa(i)/=orbital_kappa(index)) cycle
            call copy_spinor(orbitals,i,x)
            do j=1,i
                if (orbital_kappa(j)/=orbital_kappa(index)) cycle
                call copy_spinor(orbitals,j,y)
                production = integrate_weighted_radial_overlap(i,j,0)
                gram_error = max(gram_error,abs(production-merge(1.0_real64,0.0_real64,i==j)))
                write(output_unit,'(4(a,i0),2a,2(a,es25.17e3))') "SCF gram iter=",self%iteration, &
                    " update=",self%update," i=",i," j=",j," stage=",name," production=",production, &
                    " trapezoid=",inner(radial_grid(:radial_point_count),x,y)
            end do
        end do
        radial_workspace_a = saved
        write(output_unit,'(a,i0,2a,a,es25.17e3)') "SCF gram_error index=",index," stage=",name," max=",gram_error
        integration_last_index = saved_last
    end subroutine

    subroutine stage(self,index,name)
        class(sweep_trace), intent(in) :: self
        integer, intent(in) :: index
        character(*), intent(in) :: name
        real(real64) :: current(radial_point_count,2),change,peak
        integer :: phase

        call self%gram(index,name)
        call copy_spinor(orbitals,index,current)
        call spinor_change(radial_grid(:radial_point_count),self%before_update,current,change,peak,phase)
        write(output_unit,'(3(a,i0),2a,a,es25.17e3)') "SCF phase iter=",self%iteration, &
            " update=",self%update," index=",index," stage=",name, &
            " overlap=",inner(radial_grid(:radial_point_count),self%before_update,current)
        write(output_unit,'(3(a,i0),2a,2(a,i0),4(a,es25.17e3))') "SCF stage iter=",self%iteration, &
            " update=",self%update," index=",index," stage=",name," last=",orbitals%last_grid_index(index), &
            " phase=",phase," l2=",change," peak=",peak, &
            " old_origin=",self%old_origin," origin=",orbitals%origin_parameters(index)
    end subroutine

    pure real(real64) function extension_probability(grid,old,trial,common) result(tail)
        real(real64), intent(in) :: grid(:),old(:,:),trial(:,:)
        integer, intent(in) :: common
        integer :: j
        real(real64) :: delta(2)

        tail = 0
        do j=common+1,size(grid)
            delta = trial(j,:)-old(j,:)
            tail = tail+0.5_real64*(grid(min(j+1,size(grid)))-grid(j-1))*dot_product(delta,delta)
        end do
    end function

    subroutine report_trial(self,index,raw_norm,damping,old_energy,evaluated)
        use orbital_csf_basis, only: orbital_energy_parameters, previous_orbital_energy_changes
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_small_component
        class(sweep_trace), intent(inout) :: self
        integer, intent(in) :: index
        real(real64), intent(in) :: raw_norm,damping,old_energy
        logical, intent(in) :: evaluated
        real(real64) :: old(radial_point_count,2), trial(radial_point_count,2), change, peak, projected, tail
        integer :: common
        integer :: last,phase

        if (.not.allocated(self%norms)) allocate(self%norms(orbital_count))
        associate(history => self%norms(index))
            call history%observe(raw_norm)
            if (history%large > 0) write(output_unit,'(5(a,i0),a,l1)') "SCF large_norm iter=",self%iteration, &
                " update=",self%update," index=",index," consecutive=",history%large," rises=",history%rising, &
                " warning=",history%rising >= 2
        end associate
        write(output_unit,'(3(a,i0),a,l1,6(a,es25.17e3))') "SCF damping iter=",self%iteration, &
            " update=",self%update," index=",index," evaluated=", &
            evaluated, &
            " prior_weight=",self%prior_weight," prior_relative=",self%prior_change, &
            " relative=",previous_orbital_energy_changes(index)," old_energy=",old_energy, &
            " energy=",orbital_energy_parameters(index)," weight=",damping
        call copy_spinor(orbitals,index,old)
        last = trial_orbital_last_grid_index
        trial = 0
        trial(:last,1) = trial_large_component(:last)
        trial(:last,2) = trial_small_component(:last)
        call spinor_change(radial_grid(:radial_point_count),old,trial,change,peak,phase)
        common = min(last,orbitals%last_grid_index(index))
        ! Exclude the shared endpoint from the full-grid trapezoidal weights.
        tail = extension_probability(radial_grid(:radial_point_count),old,trial,common)
        write(output_unit,'(3(a,i0),2(a,es25.17e3))') "SCF support iter=",self%iteration, &
            " index=",index," common_last=",common," full_l2=",change," tail_probability=",tail
        projected = projected_change(index,radial_grid(:radial_point_count),old,trial)
        self%max_trial = max(self%max_trial,change)
        if (.not.ieee_is_finite(projected)) projected = -1
        if (projected < 0) self%max_projected = -1
        if (self%max_projected >= 0) self%max_projected = max(self%max_projected,projected)
        write(output_unit,'(a,i0,a,i0,a,i0,a,i0,a,i0,7(a,es25.17e3))') &
            "SCF trial iter=",self%iteration," index=",index," method=",radial_solution_methods(index), &
            " last=",last," phase=",phase," occupation=",orbital_occupation_weights(index), &
            " raw_norm=",raw_norm," sc_error=",orbital_self_consistency_errors(index)," damping=",damping, &
            " normalized_l2=",change," normalized_peak=",peak," projected_l2=",projected
    end subroutine

    subroutine report_levels(self,average)
        class(sweep_trace), intent(inout) :: self
        real(real64), intent(in) :: average
        real(real64) :: energy,delta,minimum,maximum,weighted,change,relative
        integer :: i,block

        if (.not.allocated(self%energies)) then
            allocate(self%energies(size(shifted_eigenvalues)))
            self%previous_average = average
        end if
        minimum = huge(minimum)
        maximum = -huge(maximum)
        weighted = 0
        do i=1,size(self%energies)
            block = level_block_indices(i)
            energy = mean_energy_by_block(block)+shifted_eigenvalues(i)
            delta = 0
            if (self%iteration > 0) delta = energy-self%energies(i)
            minimum = min(minimum,delta)
            maximum = max(maximum,delta)
            weighted = weighted+level_average_weights(i)*abs(delta)
            self%energies(i) = energy
            write(output_unit,'(3(a,i0),4(a,es25.17e3))') "SCF level iter=",self%iteration," block=",block, &
                " root=",requested_level_indices(i)," energy=",energy," delta=",delta," weight=",level_average_weights(i), &
                " damping=",mixing_damping_factors(i)
        end do
        change = average-self%previous_average
        relative = -1
        if (abs(average)>0.0_real64 .and. exponent(change)-exponent(average)<maxexponent(average)-1) &
            relative = abs(change/average)
        write(output_unit,'(a,i0,7(a,es25.17e3))') "SCF energy iter=",self%iteration," eol=",average, &
            " delta=",change," relative=",relative," abs_weighted=",weighted," max_root=",max(abs(minimum),abs(maximum)), &
            " max_interval=",maximum-minimum," threshold=",energy_scale*working_tolerance
        self%previous_average = average
    end subroutine

    subroutine report_sweep(self,orbital_passed,energy_status,streak,action)
        class(sweep_trace), intent(in) :: self
        logical, intent(in) :: orbital_passed
        integer, intent(in) :: energy_status,streak,action
        integer :: i,phase,worst
        real(real64) :: old(radial_point_count,2), current(radial_point_count,2), change,peak,max_step,max_error
        character(12) :: label

        worst = 0
        max_step = 0
        max_error = 0
        do i=1,orbital_count
            if (is_orbital_fixed(i)) cycle
            call copy_spinor(self%previous,i,old)
            call copy_spinor(orbitals,i,current)
            call spinor_change(radial_grid(:radial_point_count),old,current,change,peak,phase)
            max_step = max(max_step,change)
            if (worst==0 .or. orbital_self_consistency_errors(i)>max_error) then
                max_error = orbital_self_consistency_errors(i)
                worst = i
            end if
            write(label,'(i0,a)') orbital_principal_n(i),trim(orbital_symmetry_labels(i))
            write(output_unit,'(2(a,i0),2a,3(a,i0),5(a,es25.17e3))') "SCF accepted iter=",self%iteration, &
                " index=",i," orbital=",trim(label)," phase=",phase," old_last=",self%previous%last_grid_index(i), &
                " last=",orbitals%last_grid_index(i)," sc_error=",orbital_self_consistency_errors(i), &
                " l2=",change," peak=",peak," max_p=",maxval(abs(phase*current(:,1)-old(:,1))), &
                " max_q=",maxval(abs(phase*current(:,2)-old(:,2)))
        end do
        write(output_unit,'(a,i0,5(a,es25.17e3))') "SCF maxima iter=",self%iteration," sc_error=",max_error, &
            " tolerance=",working_tolerance," normalized_l2=",self%max_trial," projected_l2=",self%max_projected, &
            " accepted_l2=",max_step
        write(output_unit,'(a,i0,4a,2(a,l1),3(a,i0))') "SCF decision iter=",self%iteration," mode=",trim(stopping_mode), &
            " energy=",trim(energy_label(energy_status))," orbital=",orbital_passed," joint=", &
            orbital_passed.and.energy_status==energy_passed," streak=",streak," worst_index=",worst," action=",action
        flush(output_unit)
    end subroutine

    ! Each rank owns an upper-triangular column subset, diagonal last.
    ! Count the mirror of every off-diagonal entry exactly once.
    real(real64) function local_hamiltonian_square(n,rank,ranks) result(square)
        use iso_fortran_env, only: int64
        use sparse_hamiltonian_storage, only: hamiltonian_values,stored_segment_end_offsets
        integer, intent(in) :: n,rank,ranks
        integer :: column
        integer(int64) :: first,last

        first = 1
        square = 0
        do column=rank+1,n,ranks
            last = stored_segment_end_offsets(column)
            square = square+hamiltonian_values(last)**2+2*sum(hamiltonian_values(first:last-1)**2)
            first = last+1
        end do
    end function

    ! Reapply the current shifted matrix after mixing damping. Bound the
    ! diagnostic buffer to one column on each rank; all ranks serve the product.
    subroutine report_block_residuals(multiply,iteration,block,n,offset,first,levels,report,matrix_norm)
        interface
            subroutine multiply(order,width,vectors,images)
                import real64
                implicit none (type, external)
                integer, intent(in) :: order,width
                real(real64), intent(in) :: vectors(order,width)
                real(real64), intent(inout) :: images(order,width)
            end subroutine
        end interface
        integer, intent(in) :: iteration,block,n,offset,first,levels
        logical, intent(in) :: report
        real(real64), optional, intent(in) :: matrix_norm
        real(real64), allocatable :: image(:)
        real(real64) :: energy,mu_difference,denominator,residual,gram,root_norm,overlap,weighted,weighted_mu,peak_value
        integer :: k,start,j,other,peak,row

        gram = 0
        weighted = 0
        weighted_mu = 0

        allocate(image(n))
        do k=1,levels
            start = offset+(k-1)*n+1
            call multiply(n,1,csf_mixing_coefficients(start),image)
            if (report) then
                associate (v => csf_mixing_coefficients(start:start+n-1))
                    image = image-shifted_eigenvalues(first+k)*v
                    if (present(matrix_norm)) then
                        energy = mean_energy_by_block(block)+shifted_eigenvalues(first+k)
                        root_norm = norm2(v)
                        denominator = (matrix_norm+abs(energy))*root_norm
                        if (.not.positive_finite(denominator).or. &
                            .not.positive_finite(root_norm,sqrt(tiny(root_norm)))) &
                            error stop "Cannot scale saved eigenpair"
                        residual = norm2(image)
                        peak = maxloc(abs(image),dim=1)
                        mu_difference = dot_product(v,image)/dot_product(v,v)
                        if (.not.all(ieee_is_finite([residual,mu_difference]))) error stop "Invalid saved eigenpair"
                        do j=1,k
                            other = offset+(j-1)*n+1
                            overlap = dot_product(v,csf_mixing_coefficients(other:other+n-1))
                            if (j==k) overlap = overlap-1
                            gram = max(gram,abs(overlap))
                        end do
                        weighted = weighted+level_average_weights(first+k)*energy
                        weighted_mu = weighted_mu+level_average_weights(first+k)*(energy+mu_difference)
                        ! Keep only one image column, including for the Rayleigh residual.
                        peak_value = image(peak)
                        do row=1,n
                            image(row) = image(row)-mu_difference*v(row)
                        end do
                        write(output_unit,'(4(a,i0),8(a,es25.17e3))') "Quality root iter=",iteration," block=",block, &
                            " root=",requested_level_indices(first+k)," peak_row=",peak," energy=",energy, &
                            " norm=",root_norm," residual=",residual," relative=",residual/denominator, &
                            " peak=",peak_value," mu=",energy+mu_difference," delta_mu=",mu_difference, &
                            " rayleigh_residual=",norm2(image)
                        cycle
                    end if
                    write(output_unit,'(3(a,i0),2(a,es25.17e3))') "SCF residual iter=",iteration," block=",block, &
                        " root=",requested_level_indices(first+k)," residual=",norm2(image)," norm=",norm2(v)
                end associate
            end if
        end do
        if (report.and.present(matrix_norm)) write(output_unit,'(a,i0,5(a,es25.17e3))') "Quality block index=",block, &
            " frobenius=",matrix_norm," gram=",gram," shift=",mean_energy_by_block(block), &
            " weighted_energy=",weighted," weighted_mu=",weighted_mu
    end subroutine
end module scf_diagnostics
