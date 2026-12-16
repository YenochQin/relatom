! Read-only sweep diagnostics. The old orbitals and root history belong to
! one invocation of the SCF loop and are held only by the reporting rank.
module scf_diagnostics
    use iso_fortran_env, only: real64, output_unit
    use ieee_arithmetic, only: ieee_is_finite
    use scf_stopping, only: energy_label, energy_passed, energy_scale
    use scf_policy, only: stopping_mode
    use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_symmetry_labels, orbital_kappa
    use fixed_orbital_flags, only: is_orbital_fixed
    use radial_grid_state, only: radial_point_count, radial_grid
    use radial_wavefunctions, only: radial_orbital_set, orbitals => current_radial_orbitals
    use scf_iteration_state, only: orbital_occupation_weights, orbital_self_consistency_errors, radial_solution_methods
    use atomic_calculation_state, only: requested_level_indices, level_average_weights, working_tolerance
    use transition_block_indices, only: level_block_indices
    use block_mean_energies, only: mean_energy_by_block
    use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
    use scf_damping_factors, only: mixing_damping_factors
    implicit none (type, external)
    private
    public :: sweep_trace, spinor_change, report_block_residuals

    type :: sweep_trace
        type(radial_orbital_set) :: previous
        real(real64), allocatable :: energies(:)
        real(real64) :: previous_average = 0, max_trial = 0, max_projected = 0
        integer :: iteration = 0
    contains
        procedure :: start => start_sweep
        procedure :: trial => report_trial
        procedure :: finish => report_sweep
        procedure :: levels => report_levels
    end type
contains
    subroutine start_sweep(self,iteration)
        class(sweep_trace), intent(inout) :: self
        integer, intent(in) :: iteration

        self%iteration = iteration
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

    subroutine report_trial(self,index,raw_norm,damping)
        use radial_dirac_workspace, only: trial_orbital_last_grid_index, trial_large_component, trial_small_component
        class(sweep_trace), intent(inout) :: self
        integer, intent(in) :: index
        real(real64), intent(in) :: raw_norm,damping
        real(real64) :: old(radial_point_count,2), trial(radial_point_count,2), change, peak, projected
        integer :: last,phase

        call copy_spinor(orbitals,index,old)
        last = trial_orbital_last_grid_index
        trial = 0
        trial(:last,1) = trial_large_component(:last)
        trial(:last,2) = trial_small_component(:last)
        call spinor_change(radial_grid(:radial_point_count),old,trial,change,peak,phase)
        projected = projected_change(index,radial_grid(:radial_point_count),old,trial)
        self%max_trial = max(self%max_trial,change)
        if (projected < 0 .or. .not.ieee_is_finite(projected)) self%max_projected = -1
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

    ! Reapply the current shifted matrix after mixing damping. Bound the
    ! diagnostic buffer to one column on each rank; all ranks serve the product.
    subroutine report_block_residuals(multiply,iteration,block,n,offset,first,levels,report)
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
        real(real64), allocatable :: image(:)
        integer :: k,start

        allocate(image(n))
        do k=1,levels
            start = offset+(k-1)*n+1
            call multiply(n,1,csf_mixing_coefficients(start),image)
            if (report) then
                associate (v => csf_mixing_coefficients(start:start+n-1))
                    image = image-shifted_eigenvalues(first+k)*v
                    write(output_unit,'(3(a,i0),2(a,es25.17e3))') "SCF residual iter=",iteration," block=",block, &
                        " root=",requested_level_indices(first+k)," residual=",norm2(image)," norm=",norm2(v)
                end associate
            end if
        end do
    end subroutine
end module scf_diagnostics
