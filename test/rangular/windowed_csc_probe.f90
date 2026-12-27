! Exercise the real writer and contraction with synthetic AL weights and no radial solver.
program windowed_csc_probe
    use iso_fortran_env, only: int64, real64
    use grasp_parameters, only: radix => orbital_index_radix
    use angular_output, only: angular_writer
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use angular_solver_input, only: angular_input
    use angular_window_operations, only: window_result, evaluate_windows
    use scf_iteration_state, only: level_average_weights
    implicit none (type,external)
    type(angular_writer) :: writer
    type(sparse_columns) :: columns
    type(window_builder) :: tiles
    type(window_result) :: sums
    integer :: p, i
    integer, parameter :: small=(radix+1)*(radix*radix+1), large=2*small
    real(real64), parameter :: big=2.0_real64**55

    call writer%open("probe.spin-angular",0,1,1_int64,0,1,2,2,[5],0,repeat("a",64))
    writer%header%segment_capacity=128
    call writer%begin_block(1,5,1,0)
    call tiles%start(writer%header,writer%current,1,1048576_int64,columns,writer%stream)
    if (tiles%width/=2) error stop "Expected two positions per window"
    do p=1,5
        call columns%append(p,p,p)
        select case(p)
        case(1)
            call tiles%append(columns,p,p,p,33,large,big)
        case(3)
            ! A later window inserts a smaller key ahead of slot 1. The long group
            ! occupies 16 whole segments and must be skippable as a unit.
            call tiles%append(columns,p,p,p,33,large,-big)
            do i=1,2048
                call tiles%append(columns,p,p,p,33,small,1.0_real64)
            end do
            call tiles%append(columns,p,p,p,33,large,1.0_real64)
        end select
        if (columns%pending==tiles%width) &
            call tiles%flush(writer%header,writer%current,columns,writer%stream,writer%staging_path)
    end do
    call columns%finish(5)
    call tiles%finish(writer%header,writer%current,columns,writer%stream,writer%staging_path)
    call writer%close_block()
    call writer%prepare_completion()
    call writer%finish()
    call writer%publish()

    allocate(level_average_weights(5))
    level_average_weights=1
    call angular_input%open("probe.spin-angular",0,1,1)
    call angular_input%select_block(1)
    if (any(angular_input%current%canonical_index/=[2,1])) error stop "Slot permutation lost"
    call evaluate_windows(1,sums,no_clock,1,required=[.false.,.true.])
    if (angular_input%reads/=2 .or. sums%skipped_bytes/=16*128*11) error stop "Unexpected segment coverage"
    if (sums%contributions/=3 .or. sums%evaluations/=4) error stop "Empty tail or skipped group"
    ! ((big - big) + 1) must survive across windows, including duplicate positions.
    if (transfer(sums%values(2),0_int64)/=transfer(1.0_real64,0_int64)) error stop "Reordered sum"
    call evaluate_windows(1,sums,no_clock,17,required=[.true.,.true.],absolute=.true.)
    if (angular_input%reads/=20 .or. sums%contributions/=2051) error stop "Long group lost"
    if (transfer(sums%values(1),0_int64)/=transfer(2048.0_real64,0_int64)) error stop "Bad long sum"
    if (transfer(sums%absolute(2),0_int64)/=transfer(2*big,0_int64)) error stop "Bad absolute sum"
    call angular_input%close()
    deallocate(level_average_weights)
contains
    real(real64) function no_clock()
        no_clock=0
    end function
end program windowed_csc_probe
