! Diagnostic only: rebuild the instantaneous fields before a selected update.
! The ordinary build immediately following this probe owns all accepted fields.
module scf_phase_probe_mpi
    use iso_fortran_env, only: real64,output_unit
    use mpi_state, only: mpi_rank,mpi_process_count,mpi_comm_world,mpi_success,mpi_integer,mpi_double_precision, &
        mpi_bcast,mpi_reduce,mpi_allreduce,mpi_sum
    use mpi_io_errors, only: abort_input_mpi,fail_input_io_mpi
    use scf_phase_analysis, only: parse_probe,valid_probe,phase_sign,label_sign,energy_condition
    implicit none (type, external)
    private
    public :: configure_probes, probe_update
contains
    subroutine configure_probes(sites,order,budget,enabled)
        integer, allocatable, intent(out) :: sites(:,:)
        integer, intent(in) :: order(:),budget
        logical, intent(in) :: enabled
        character(:), allocatable :: text
        integer :: length,status,n,i,start,stop
        logical :: ok

        n = 0
        if (mpi_rank==0) then
            call get_environment_variable("RELATOM_SCF_PHASE_PROBE",length=length)
            if (length>0) then
                if (.not.enabled) call fail_input_io_mpi(0,-1,"Phase probe requires detailed live EOL")
                allocate(character(length)::text)
                call get_environment_variable("RELATOM_SCF_PHASE_PROBE",text,status=status)
                if (status/=0) call fail_input_io_mpi(status,-1,"Cannot read phase probe")
                n = 1
                do i=1,length
                    if (text(i:i)==",") n = n+1
                end do
            end if
        end if
        call mpi_bcast(n,1,mpi_integer,0,mpi_comm_world,status)
        if (status/=mpi_success) call abort_input_mpi()
        if (n==0) return
        allocate(sites(4,n))
        if (mpi_rank==0) then
            start = 1
            do i=1,n
                stop = index(text(start:),",")+start-1
                if (i==n) stop = length+1
                call parse_probe(text(start:stop-1),sites(:,i),ok)
                if (ok) ok = valid_probe(sites(:,i),order,budget)
                if (.not.ok) &
                    call fail_input_io_mpi(0,-1,"Invalid phase probe, expected sweep:update:previous_index:second_or_0")
                start = stop+1
            end do
        end if
        call mpi_bcast(sites,size(sites),mpi_integer,0,mpi_comm_world,status)
        if (status/=mpi_success) call abort_input_mpi()
    end subroutine

    subroutine probe_update(sites,iteration,update,target)
        use mcp_density_contractions, only: prepare_contractions
        use radial_grid_state, only: radial_point_count
        integer, intent(in) :: sites(:,:),iteration,update,target
        real(real64), allocatable :: baseline(:,:),fields(:,:)
        real(real64) :: value,base_value
        integer :: i,k,flips(2)

        do i=1,size(sites,2)
            if (sites(1,i)/=iteration.or.sites(2,i)/=update) cycle
            if (.not.allocated(baseline)) then
                call prepare_contractions(.true.,target)
                allocate(baseline(radial_point_count,9),fields(radial_point_count,9))
                call evaluate("A",[0,0],fields,value)
                baseline = fields
                base_value = value
            end if
            do k=1,merge(1,3,sites(4,i)==0)
                select case(k)
                case(1)
                    flips = [sites(3,i),0]
                case(2)
                    flips = [sites(4,i),0]
                case(3)
                    flips = sites(3:4,i)
                end select
                call evaluate("B",flips,fields,value)
                call evaluate("C",flips,fields,value)
            end do
        end do
    contains
        subroutine evaluate(branch,partners,field,energy)
            use angular_potential_replay, only: replay_potential
            use rmcdhf_mcp_io, only: mcp_now,profile_channel
            use build_direct_radial_potential_interface, only: build_direct_radial_potential
            use build_exchange_radial_potential_interface, only: build_exchange_radial_potential
            use apply_lagrange_constraints_interface, only: apply_lagrange_constraints
            use apply_off_diagonal_integrals_interface, only: apply_off_diagonal_integrals
            use radial_potential, only: y=>orbital_y_potential
            use scf_radial_potentials, only: xp=>large_exchange_source, xq=>small_exchange_source
            use solve_radial_eigenvalue_interface, only: solve_radial_eigenvalue
            character, intent(in) :: branch
            integer, intent(in) :: partners(2)
            real(real64), intent(out) :: field(:,:),energy
            real(real64) :: local(size(field,1),9),sums(2,2),totals(3,2),terms(5),change(9),delta
            real(real64) :: stats(3,2)
            integer :: density_flips(2),frozen(2),status,n,j

            n = size(field,1)
            density_flips = 0
            frozen = 0
            if (branch=="C") density_flips = partners
            if (branch=="B") frozen = partners
            call replay_potential(.true.,target,mpi_rank,mpi_process_count,mcp_now,profile_channel,density_flips,sums)
            call sign_radial_factors(partners)
            call build_direct_radial_potential(target)
            call build_exchange_radial_potential(target)
            local(:,1) = y(:n)
            local(:,2) = xp(:n)
            local(:,3) = xq(:n)
            call apply_lagrange_constraints(target,mpi_process_count,frozen)
            local(:,4) = xp(:n)-local(:,2)
            local(:,5) = xq(:n)-local(:,3)
            local(:,8) = xp(:n)
            local(:,9) = xq(:n)
            call apply_off_diagonal_integrals
            local(:,8) = xp(:n)-local(:,8)
            local(:,9) = xq(:n)-local(:,9)
            local(:,6) = xp(:n)
            local(:,7) = xq(:n)
            stats(:2,:) = sums
            stats(3,:) = abs(sums(1,:))
            call mpi_reduce(stats,totals,6,mpi_double_precision,mpi_sum,0,mpi_comm_world,status)
            if (status/=mpi_success) call abort_input_mpi()
            ! Use the same count and collective as the production field builds.
            do j=1,size(field,2)
                call mpi_allreduce(local(:,j),field(:,j),n,mpi_double_precision,mpi_sum,mpi_comm_world,status)
                if (status/=mpi_success) call abort_input_mpi()
            end do
            energy = 0
            if (mpi_rank/=0) return
            y(:n) = field(:,1)
            xp(:n) = field(:,6)
            xq(:n) = field(:,7)
            energy = solve_radial_eigenvalue(target,terms)
            delta = 0
            change = 0
            if (branch/="A") then
                delta = energy-base_value
                change = maxval(abs(field-baseline),dim=1)
            end if
            write(output_unit,'(3(a,i0),2a,2(a,i0),8(a,es25.17e3))') "SCF probe iter=",iteration," update=",update, &
                " target=",target," branch=",branch," first=",partners(1)," second=",partners(2), &
                " raw=",energy," delta_a=",delta," condition=",energy_condition(terms,energy), &
                " b1=",terms(1)," b2=",terms(2)," b3=",terms(3)," b4=",terms(4)," b5=",terms(5)
            write(output_unit,'(2a,15(a,es25.17e3))') "SCF probe_fields branch=",branch, &
                " one_sum=",totals(1,1)," one_abs=",totals(2,1)," two_sum=",totals(1,2)," two_abs=",totals(2,2), &
                " one_rank_abs=",totals(3,1)," two_rank_abs=",totals(3,2), &
                " dy=",change(1)," dxp=",change(2)," dxq=",change(3)," dlp=",change(4)," dlq=",change(5), &
                " doff_p=",change(8)," doff_q=",change(9)," dtotal_p=",change(6)," dtotal_q=",change(7)
        end subroutine
    end subroutine

    ! Signed factors act on the freshly replayed work arrays, never on
    ! the orbital table, CI vectors, multipliers or cached contractions.
    subroutine sign_radial_factors(flips)
        use scf_iteration_state, only: direct_coefficient_count,direct_coefficients,direct_orbital_indices, &
            y_potential_coefficient_count,y_potential_coefficients,y_potential_coefficient_labels, &
            exchange_coefficient_count,exchange_coefficients,exchange_coefficient_labels
        integer, intent(in) :: flips(2)
        integer :: i

        do i=1,direct_coefficient_count
            direct_coefficients(i) = direct_coefficients(i)*phase_sign(direct_orbital_indices(i),flips)
        end do
        do i=1,y_potential_coefficient_count
            y_potential_coefficients(i) = y_potential_coefficients(i)*label_sign(y_potential_coefficient_labels(i),flips)
        end do
        do i=1,exchange_coefficient_count
            exchange_coefficients(i) = exchange_coefficients(i)*label_sign(exchange_coefficient_labels(i),flips)
        end do
    end subroutine
end module scf_phase_probe_mpi
