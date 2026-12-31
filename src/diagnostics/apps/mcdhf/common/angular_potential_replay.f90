module angular_potential_replay
    use potential_channels, only: potential_cursor
    use orbital_potential_terms, only: diagonal_terms, add_groups
    use angular_contractions, only: on_demand,replay_index
    use orbital_csf_basis, only: orbital_count
    use scf_iteration_state, only: y_potential_coefficient_count,exchange_coefficient_count
    use iso_fortran_env, only: int64,real64
    use angular_group_operations, only: wall_clock, channel_report
    use angular_contractions, only: scan_sample,begin_scan,finish_scan,density_epoch
    use angular_verification, only: verification_enabled,log_bits
    use potential_index_profile, only: potential_tick
    use solver_profile, only: solver_now,solver_profile_enabled,record_solver_stage
    use scf_iteration_state, only: direct_coefficient_count,direct_orbital_indices,direct_coefficients, &
        y_potential_coefficient_labels,y_potential_coefficients,exchange_coefficient_labels,exchange_coefficients
    implicit none (type, external)
    private
    public :: replay_potential
contains
    subroutine replay_potential(extended_optimal_level, orbital_index, mpi_rank, mpi_process_count, clock, report, &
        density_flips,group_sums)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital_index,mpi_rank,mpi_process_count
        type(potential_cursor) :: cursor
        integer :: diagonal_y,diagonal_x
        integer, optional, intent(in) :: density_flips(2)
        real(real64), optional, intent(out) :: group_sums(2,2)
        procedure(wall_clock) :: clock
        procedure(channel_report) :: report
        integer :: coefficient_index
        type(scan_sample) :: sample
        real(real64) :: potential_setup_start_time

        cursor%clock=>clock
        cursor%report=>report
        cursor%probe=present(density_flips)
        if (cursor%probe) cursor%flips=density_flips
        cursor%measure_absolute=present(group_sums)
        call cursor%initialize(orbital_index,extended_optimal_level,on_demand.or.cursor%probe.or.cursor%measure_absolute)
        potential_setup_start_time=solver_now()
        call diagonal_terms(extended_optimal_level,orbital_index,mpi_rank,mpi_process_count,cursor%weight)
        if (solver_profile_enabled()) call record_solver_stage("density_evaluation",0,orbital_index,0, &
            solver_now()-potential_setup_start_time,source="potential")
        ! Replay the one-electron groups in block and label order.
        call begin_scan(sample)
        call cursor%stats%begin(density_epoch,.not.cursor%direct)
        if (cursor%indexed) then
            replay_index%slots(:orbital_count)=0
            call replay_index%lookup%observe_prefix(4_int64*orbital_count)
        end if
        diagonal_y=y_potential_coefficient_count
        diagonal_x=exchange_coefficient_count
        call add_groups(cursor,diagonal_y,diagonal_x)
        if (present(group_sums)) group_sums=cursor%sums
        if (present(density_flips) .or. present(group_sums)) then
            call finish_scan(sample,orbital_index,"phase")
        else if (cursor%direct) then
            call finish_scan(sample,orbital_index,"replay")
        else
            if (cursor%stats%active) then
                cursor%stats%elapsed=potential_tick()-cursor%stats%started
                cursor%stats%appended=[direct_coefficient_count,y_potential_coefficient_count-diagonal_y, &
                    exchange_coefficient_count-diagonal_x]
            end if
            call finish_scan(sample,orbital_index,"table")
            call cursor%stats%report(density_epoch,mpi_rank,orbital_index,replay_index)
        end if
        if (verification_enabled.and..not.present(density_flips)) then
            do coefficient_index = 1, direct_coefficient_count
                call log_bits("DA",orbital_index,0,coefficient_index,int(direct_orbital_indices(coefficient_index), &
                    & int64),direct_coefficients(coefficient_index))
            end do
            do coefficient_index = 1, y_potential_coefficient_count
                call log_bits("YA",orbital_index,0,coefficient_index, &
                    & int(y_potential_coefficient_labels(coefficient_index),int64),y_potential_coefficients(coefficient_index))
            end do
            do coefficient_index = 1, exchange_coefficient_count
                call log_bits("XA",orbital_index,0,coefficient_index, &
                    & int(exchange_coefficient_labels(coefficient_index),int64),exchange_coefficients(coefficient_index))
            end do
        end if
    end subroutine
end module angular_potential_replay
