! Probe the suite's MPI reduction at the actual scalar and profile message sizes.
! With three nonzero operands, the unit survives only if the large pair cancels first.
program isotope_sum_order
    use iso_fortran_env, only: real64
    use mpi_state, only: mpi_init, mpi_comm_rank, mpi_comm_world, mpi_rank, mpi_process_count, mpi_comm_size, mpi_finalize
    use mpi_utilities, only: reduce_mpi_real_sum_to_root
    implicit none (type, external)

    integer :: left, right, other, length, argument, status
    real(real64), allocatable :: values(:)
    character(32) :: text

    if (command_argument_count() == 0) error stop "Supply one or more positive MPI element counts"
    call mpi_init()
    call mpi_comm_rank(mpi_comm_world,mpi_rank)
    call mpi_comm_size(mpi_comm_world,mpi_process_count)
    do argument = 1,command_argument_count()
        call get_command_argument(argument,text)
        read(text,*,iostat=status) length
        if (status /= 0) error stop "Invalid MPI element count"
        if (length < 1) error stop "Expected positive MPI element count"
        allocate(values(length))
        do left = 0,mpi_process_count-1
            do right = left+1,mpi_process_count-1
                do other = 0,mpi_process_count-1
                    if (other == left .or. other == right) cycle
                    values = 0.0_real64
                    if (mpi_rank == left) values = 2.0_real64**55
                    if (mpi_rank == right) values = -2.0_real64**55
                    if (mpi_rank == other) values = 1.0_real64
                    call reduce_mpi_real_sum_to_root(values,length)
                    if (mpi_rank /= 0) cycle
                    if (any(values /= values(1))) error stop "Different merge orders within one array"
                    if (values(1) == 1.0_real64) print '(4(i0,1x))',length,left,right,other
                end do
            end do
        end do
        deallocate(values)
    end do
    call mpi_finalize()
end program isotope_sum_order
