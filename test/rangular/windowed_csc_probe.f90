! Exercise the real writer and contraction with synthetic AL weights and no radial solver.
program windowed_csc_probe
    use application_config, only: install_config
    use iso_c_binding, only: nul => c_null_char
    use iso_fortran_env, only: int64, real64
    use grasp_parameters, only: radix => orbital_index_radix
    use angular_output, only: angular_writer
    use rangular_profile, only: open_stage_profile,close_stage_profile
    use angular_columns, only: sparse_columns
    use angular_window_writer, only: window_builder
    use angular_window_storage, only: pack_window_directory,slot_limit
    use angular_solver_input, only: angular_input
    use angular_reader, only: row_loan
    use angular_reader_memory, only: reader_arrays
    use sparse_hamiltonian_storage, only: matrix_partner_indices
    use angular_window_operations, only: window_result, evaluate_windows
    use scf_iteration_state, only: level_average_weights
    implicit none (type,external)
    type(angular_writer) :: writer
    type(sparse_columns) :: columns
    type(window_builder) :: tiles
    type(window_result) :: sums
    integer :: p, i, words(4),field
    integer, parameter :: small=(radix+1)*(radix*radix+1), large=2*small
    real(real64), parameter :: big=2.0_real64**55

    character(16) :: probe_mode

    call get_command_argument(1,probe_mode)
    if (probe_mode=="direct") then
        call install_config("window-test","window_power"//nul//"1"//nul//"density_mode"//nul//"direct"//nul)
    else
        call install_config("window-test","window_power"//nul//"1"//nul//"density_mode"//nul//"block"//nul)
    end if
    ! A negative compact *word* (all bits set) must remain a one-word run.
    ! The wide marker belongs only to the fourth window header field.
    words=[slot_limit,2047,1,2048]
    call pack_window_directory(words,2,slot_limit,field)
    if (field/=3 .or. any(words(:3)/=[-1,1,2048])) error stop "Bad compact boundary"
    call open_stage_profile("writer.csv")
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
    call tiles%finish(writer,columns)
    call columns%release()
    call writer%close_block()
    call writer%prepare_completion()
    call writer%finish()
    call writer%publish()
    call close_stage_profile()

    allocate(level_average_weights(5))
    level_average_weights=1
    call angular_input%open("probe.spin-angular",0,1,1)
    call angular_input%select_block(1)
    call check_loan()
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
    block
        type(window_result) :: cached
        integer(int64) :: bytes
        call angular_input%open("probe.spin-angular",0,1,1)
        call angular_input%preload()
        if (angular_input%file%unit/=-1 .or. angular_input%reads/=18) error stop "Expected one complete preload"
        bytes = angular_input%sparse_bytes+angular_input%directory_bytes+angular_input%payload_bytes
        if (bytes/=angular_input%file%blocks(1)%block_end-angular_input%file%blocks(1)%sparse_offset) &
            error stop "Preload byte count"
        call angular_input%select_block(1)
        call check_loan()
        call evaluate_windows(1,cached,no_clock,1,required=[.false.,.true.])
        if (cached%contributions/=3 .or. cached%values(2)/=1.0_real64) error stop "Resident selection"
        call evaluate_windows(1,cached,no_clock,17,required=[.true.,.true.],absolute=.true.)
        if (any(transfer(sums%values,[0_int64])/=transfer(cached%values,[0_int64])) .or. &
            any(transfer(sums%absolute,[0_int64])/=transfer(cached%absolute,[0_int64]))) &
            error stop "Resident scan changed accumulation"
        if (angular_input%reads/=18 .or. cached%skipped_bytes/=0) error stop "Resident scan performed I/O"
        call angular_input%close()
        if (allocated(angular_input%resident) .or. angular_input%resident_bytes/=0) error stop "Resident storage leaked"
    end block
    deallocate(level_average_weights)
    call check_phase()
    sums=window_result()
contains
    subroutine check_loan()
        type(row_loan) :: loan
        integer(int64) :: before
        character(16) :: scenario
        call get_command_argument(1,scenario)
        before=reader_arrays()
        call angular_input%borrow_row_indices(1,matrix_partner_indices,loan)
        if (allocated(angular_input%current%row_indices)) error stop "reader kept the rows"
        if (any(matrix_partner_indices/=[1,2,3,4,5])) error stop "bad borrowed rows"
        if (reader_arrays()/=before .or. angular_input%borrowed_bytes()/=20) error stop "loan changed charge"
        select case(scenario)
        case("close")
            call angular_input%close()
        case("select")
            call angular_input%select_block(1)
        case("double")
            call angular_input%borrow_row_indices(1,matrix_partner_indices,loan)
        case("wrong")
            call angular_input%return_row_indices(2,matrix_partner_indices,loan)
        end select
        call angular_input%return_row_indices(1,matrix_partner_indices,loan)
        if (allocated(matrix_partner_indices)) error stop "matrix kept the rows"
        if (any(angular_input%current%row_indices/=[1,2,3,4,5])) error stop "bad returned rows"
        if (reader_arrays()/=before .or. angular_input%borrowed_bytes()/=0) error stop "return changed charge"
    end subroutine

    ! The first window ends inside column 2. The T group spans all three
    ! windows. A single orbital phase change flips just two off-diagonals.
    subroutine check_phase()
        use iso_fortran_env, only: int8
        use orbital_csf_basis, only: csf_subshell_occupations
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block,eigenvector_counts_by_block
        use symmetry_block_offsets, only: csf_offsets_by_block,eigenvalue_offsets_by_block,mixing_offsets_by_block
        use eigenstate_expansions, only: csf_mixing_coefficients
        use sparse_density, only: configure_density,density_policy
        integer, parameter :: row(6)=[1,1,2,1,2,3],col(6)=[1,2,2,3,3,3]
        integer, parameter :: phases(2,3)=reshape([0,0,1,0,1,2],[2,3])
        real(real64), parameter :: expected(3)=[-3.5_real64,-0.5_real64,-3.5_real64]
        integer :: j
        call configure_density()
        call writer%open("phase.spin-angular",0,1,2_int64,0,1,2,2,[3],0,repeat("b",64))
        call writer%begin_block(1,3,1,0)
        call tiles%start(writer%header,writer%current,1,1048576_int64,columns,writer%stream)
        do j=1,6
            call columns%append(col(j),row(j),j)
            select case(j)
            case(2)
                call tiles%append(columns,2,1,j,31,radix+2,2.0_real64)
            case(3)
                call tiles%append(columns,2,2,j,33,small,-4.0_real64)
            case(4,5)
                call tiles%append(columns,3,row(j),j,31,radix+2,merge(4.0_real64,8.0_real64,j==4))
            end select
            if (columns%pending==tiles%width) &
                call tiles%flush(writer%header,writer%current,columns,writer%stream,writer%staging_path)
        end do
        call columns%finish(6)
        call tiles%finish(writer,columns)
        call columns%release()
        call writer%close_block()
        call writer%prepare_completion()
        call writer%finish()
        call writer%publish()

        allocate(csf_counts_by_block(1),eigenvector_counts_by_block(1),csf_subshell_occupations(2,3))
        allocate(csf_offsets_by_block(1),eigenvalue_offsets_by_block(1),mixing_offsets_by_block(1))
        allocate(csf_mixing_coefficients(3),level_average_weights(3))
        csf_counts_by_block=3
        eigenvector_counts_by_block=1
        csf_offsets_by_block=0
        eigenvalue_offsets_by_block=0
        mixing_offsets_by_block=0
        csf_subshell_occupations=reshape([2_int8,0_int8,1_int8,1_int8,0_int8,2_int8],[2,3])
        csf_mixing_coefficients=[0.5_real64,0.25_real64,-0.5_real64]
        level_average_weights=1
        call angular_input%open("phase.spin-angular",0,1,1)
        call angular_input%select_block(1)
        do j=1,3
            call evaluate_windows(1,sums,no_clock,1,eol=.true.,required=[.true.,.false.], &
                flips=phases(:,j),absolute=.true.)
            if (transfer(sums%values(1),0_int64)/=transfer(expected(j),0_int64) .or. &
                transfer(sums%values(2),0_int64)/=transfer(-0.25_real64,0_int64) .or. &
                transfer(sums%absolute(1),0_int64)/=transfer(4.5_real64,0_int64)) error stop "EOL phase mismatch"
            if ((sums%density_bytes==0).neqv.(density_policy=="direct")) error stop "Incorrect density path"
        end do
        ! The interactive reader rejects a blank block. Exercise the lower-level
        ! EOL interface with no roots and ensure no previous sum is retained.
        eigenvector_counts_by_block=0
        call evaluate_windows(1,sums,no_clock,1,eol=.true.,required=[.true.,.true.],absolute=.true.)
        if (any(abs(sums%values)>0.0_real64) .or. any(sums%absolute>0.0_real64)) error stop "Nonzero empty EOL block"
        eigenvector_counts_by_block=1
        level_average_weights=[0.25_real64,0.5_real64,0.25_real64]
        call evaluate_windows(1,sums,no_clock,1,eol=.false.,required=[.true.,.true.])
        if (transfer(sums%values(1),0_int64)/=transfer(0.0_real64,0_int64) .or. &
            transfer(sums%values(2),0_int64)/=transfer(-2.0_real64,0_int64)) error stop "AL mismatch"
        call angular_input%close()
        deallocate(csf_counts_by_block,eigenvector_counts_by_block,csf_subshell_occupations)
        deallocate(csf_offsets_by_block,eigenvalue_offsets_by_block,mixing_offsets_by_block)
        deallocate(csf_mixing_coefficients,level_average_weights)
    end subroutine

    real(real64) function no_clock()
        no_clock=0
    end function
end program windowed_csc_probe
