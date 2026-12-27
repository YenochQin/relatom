program isotope_group_collectives_test
    use iso_fortran_env, only: real64
    use mpi_state, only: mpi_init, mpi_finalize, mpi_comm_rank, mpi_comm_size, mpi_rank, mpi_process_count, mpi_comm_world
    use isotope_group_collectives, only: start_mpi_groups, gather_groups
    use isotope_fixed_groups, only: group_values,group_count,slot_count
    use isotope_fixed_groups, only: next_column, select_cached_column, level_density_profiles, release_groups
    use isotope_shift_options, only: total_sms_by_level
    implicit none (type, external)

    integer :: column
    real(real64), parameter :: large = 2.0_real64**54
    real(real64) :: value

    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,mpi_rank)
    call mpi_comm_size(mpi_comm_world,mpi_process_count)
    call start_mpi_groups(2,3,.true.)
    if (allocated(group_values) .neqv. (mpi_rank == 0)) error stop "root-only allocation"
    if (mpi_rank == 0) then
        if (size(group_values,3) /= group_count) error stop "root slots"
    end if
    call release_groups()
    call start_mpi_groups(2,3,.false.)
    if (size(group_values,3) /= slot_count(mpi_rank,mpi_process_count,.false.)) error stop "distributed slots"

    ! Columns 1 and 385 cancel inside group zero. The unit in column 2
    ! survives only when the two cycles are accumulated in the same slot.
    column = 0
    do while (next_column(column,400))
        select case (column)
        case (1)
            value = large
        case (2)
            value = 1.0_real64
        case (385)
            value = -large
        case default
            value = 0.0_real64
        end select
        total_sms_by_level(1) = total_sms_by_level(1)+value
        total_sms_by_level(2) = total_sms_by_level(2)+column
    end do
    do column = 1,400
        if (.not. select_cached_column(column)) cycle
        level_density_profiles(2,3) = level_density_profiles(2,3)+column
    end do
    call gather_groups()
    if (mpi_rank == 0) then
        if (any(total_sms_by_level /= [1.0_real64,80200.0_real64])) error stop "distributed SMS groups"
        if (level_density_profiles(2,3) /= 80200.0_real64) error stop "distributed cached profile"
    end if
    call release_groups()
    call mpi_finalize()
end program
