! Read the same sparse blocks and integral groups for the matrix and orbital equations.
module rmcdhf_mcp_io
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input
    use angular_window_storage, only: structure_bytes
    use angular_contractions, only: mcp_epoch => density_epoch
    use angular_group_operations, only: channel_scan
    use potential_index_profile, only: open_potential_profile,close_potential_profile
    use angular_verification, only: verification_enabled, open_verification, close_verification, log_bits, log_radial_grid
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank, mpi_wtime
    implicit none (type, external)
    private

    public :: read_mcp_options, start_mcp_logs, close_mcp_input
    public :: read_sparse, profile_channel, profile_sparse, profile_indexed_matrix_skip, profile_stage, &
        profile_cache, log_bits, log_radial_grid, mcp_epoch, verification_enabled, logging_enabled, mcp_now

    logical :: logging_enabled = .false., verify_requested = .false.
    ! Limit the inner loop. The shard header determines the physical segment size.
    integer, parameter :: max_read_batch_records = 262144
    integer, protected, public :: read_batch_records = 65536
    integer :: trace_unit = -1
contains

    subroutine read_mcp_options(read_only)
        logical, intent(in) :: read_only
        character(len=*), parameter :: batch_option_prefix = "--spin-angular-read-batch="
        integer :: argument_index, option_read_status, requested_batch_records
        character(len=64) :: argument
        character(:), allocatable :: batch_value_text
        character(len=80) :: batch_range_error_message
        write(batch_range_error_message,'("spin-angular batch must contain 1 to ",I0," records")') max_read_batch_records
        argument_index = 1
        do while (argument_index <= command_argument_count())
            call get_command_argument(argument_index,argument,status=option_read_status)
            if (option_read_status /= 0) call fail_input_io_mpi(option_read_status,-1,"spin-angular command-line option")
            select case (argument)
            case ("--spin-angular-trace")
                logging_enabled = .true.
            case ("--spin-angular-verify")
                verify_requested = .true.
            case default
                if (index(argument,batch_option_prefix) /= 1) &
                    call fail_input_io_mpi(0,-1,"spin-angular unknown option "//trim(argument))
                batch_value_text = trim(argument(len(batch_option_prefix)+1:))
                if (len(batch_value_text) == 0 .or. verify(batch_value_text,"0123456789") /= 0) &
                    call fail_input_io_mpi(0,-1,trim(batch_range_error_message))
                read(batch_value_text,*,iostat=option_read_status) requested_batch_records
                if (option_read_status /= 0) call fail_input_io_mpi(option_read_status,-1,"spin-angular invalid read batch size")
                if (requested_batch_records < 1 .or. &
                    & requested_batch_records > max_read_batch_records) call fail_input_io_mpi(0,-1,trim(batch_range_error_message))
                read_batch_records = requested_batch_records
            end select
            argument_index = argument_index + 1
        end do
        if (read_only.and.(logging_enabled.or.verify_requested)) &
            call fail_input_io_mpi(0,-1,"SCF replay cannot write angular logs")
    end subroutine read_mcp_options

    subroutine start_mcp_logs(log_file_prefix)
        character(*), intent(in) :: log_file_prefix
        integer :: open_status
        if (logging_enabled) then
            open(newunit=trace_unit,file=trim(log_file_prefix)//".io.csv",status="replace",action="write",iostat=open_status)
            if (open_status /= 0) call fail_input_io_mpi(open_status,trace_unit,"spin-angular open I/O log")
            call open_potential_profile(log_file_prefix,"replace")
            write(trace_unit,"(A)") "phase,source,epoch,rank,orbital,block,channel,sparse_blocks,groups_read,groups_skipped,"// &
                "contributions,skipped_contributions,bytes_read,bytes_skipped,max_group,wall_seconds,structure_bytes,"// &
                "table_bytes,solver_bytes,peak_estimate_bytes,reason"
        end if
        if (verify_requested) call open_verification(trim(log_file_prefix)//".bits","replace")
    end subroutine start_mcp_logs

    subroutine close_mcp_input()
        call angular_input%close()
        if (logging_enabled) close(trace_unit)
        call close_potential_profile()
        call close_verification()
    end subroutine close_mcp_input

    real(real64) function mcp_now()
        mcp_now = 0.0_real64
        if (logging_enabled) mcp_now = mpi_wtime()
    end function mcp_now

    subroutine profile(phase, source, orbital, block, channel, sparsity, groups, skipped, contributions, skipped_contributions, &
        bytes, skipped_bytes, largest, elapsed, structure, table, solver, peak, reason)
        character(*), intent(in) :: phase, source, reason
        integer, intent(in) :: orbital, block, channel, sparsity
        integer(int64), intent(in) :: groups, skipped, contributions, skipped_contributions, bytes, skipped_bytes, largest, &
            structure, table, solver, peak
        real(real64), intent(in) :: elapsed
        if (.not. logging_enabled) return
        write(trace_unit,'(2(A,","),13(I0,","),ES16.8E3,4(",",I0),",",A)') phase,source,mcp_epoch,mpi_rank,orbital,block,channel, &
            sparsity,groups,skipped,contributions,skipped_contributions,bytes,skipped_bytes,largest,elapsed, &
            structure,table,solver,peak,reason
    end subroutine profile

    subroutine profile_stage(phase, orbital, block, stage_start_time)
        character(*), intent(in) :: phase
        integer, intent(in) :: orbital, block
        real(real64), intent(in) :: stage_start_time
        if (.not. logging_enabled) return
        call profile(phase,"",orbital,block,0,0,0_int64,0_int64,0_int64,0_int64,0_int64,0_int64,0_int64, &
            mpi_wtime()-stage_start_time,0_int64,0_int64,0_int64,0_int64,"")
    end subroutine profile_stage

    subroutine profile_cache(sparse_structure_bytes, contraction_table_bytes, solver_workspace_bytes, peak_workspace_bytes, reason)
        integer(int64), intent(in) :: sparse_structure_bytes, contraction_table_bytes, solver_workspace_bytes, peak_workspace_bytes
        character(*), intent(in) :: reason
        if (.not. logging_enabled) return
        call profile("cache","",0,0,0,0,0_int64,0_int64,0_int64,0_int64,0_int64,0_int64,0_int64, &
            0.0_real64,sparse_structure_bytes,contraction_table_bytes,solver_workspace_bytes,peak_workspace_bytes,reason)
    end subroutine profile_cache

    subroutine profile_channel(source, orbital, cursor)
        character(*), intent(in) :: source
        integer, intent(in) :: orbital
        type(channel_scan), intent(in) :: cursor
        character(len=80) :: detail
        if (.not. logging_enabled) return
        if (source == "contraction") then
            write(detail,'("evaluations=",i0," hits=",i0)') cursor%evaluations,cursor%hits
            call profile("density",trim(cursor%density_mode),orbital,cursor%block,cursor%channel,0, &
                0_int64,0_int64,cursor%contributions,0_int64,0_int64,0_int64,0_int64, &
                cursor%precompute_seconds,0_int64,cursor%density_bytes,0_int64,0_int64,trim(detail))
        end if
        if (cursor%sparse_bytes > 0) call profile_sparse(source,orbital,cursor%block,cursor%sparse_bytes, &
            angular_input%current%local_columns,angular_input%current%sparse_positions)
        write(detail,'("ANG-CSFS batch_records=",I0," payload_reads=",I0)') read_batch_records,cursor%payload_reads
        call profile("channel",source,orbital,cursor%block,cursor%channel,0,cursor%groups_read,cursor%groups_skipped, &
            cursor%contributions,cursor%skipped_contributions,cursor%bytes_read,cursor%bytes_skipped, &
                & cursor%largest_group_contribution_count, &
            0.0_real64,0_int64,0_int64,0_int64,0_int64,trim(detail))
        call profile("directory",trim(source)//"_detail",orbital,cursor%block,cursor%channel,0,0_int64,0_int64, &
            0_int64,0_int64,cursor%directory_bytes,0_int64,0_int64, &
            cursor%directory_seconds,0_int64,0_int64,0_int64,0_int64,"")
        call profile("decode",trim(source)//"_detail",orbital,cursor%block,cursor%channel,0,cursor%groups_read, &
            0_int64,0_int64,0_int64,0_int64,0_int64,0_int64,cursor%decode_seconds,0_int64,0_int64,0_int64,0_int64,"")
        call profile("payload",trim(source)//"_detail",orbital,cursor%block,cursor%channel,0,0_int64,0_int64, &
            cursor%contributions,0_int64,cursor%bytes_read-cursor%directory_bytes,0_int64,0_int64, &
            cursor%payload_seconds,0_int64,0_int64, &
            0_int64,0_int64,"")
        call profile("accumulate",trim(source)//"_detail",orbital,cursor%block,cursor%channel,0,0_int64,0_int64, &
            cursor%contributions,0_int64,0_int64,0_int64,0_int64,cursor%accumulate_seconds,0_int64,0_int64,0_int64, &
            0_int64,"")
        call profile("radial_integral",trim(source)//"_detail",orbital,cursor%block,cursor%channel,0,0_int64,0_int64, &
            0_int64,0_int64,0_int64,0_int64,0_int64,cursor%radial_seconds,0_int64,0_int64,0_int64,0_int64,"")
    end subroutine profile_channel

    subroutine profile_indexed_matrix_skip(symmetry_block_index)
        integer, intent(in) :: symmetry_block_index
        if (.not. logging_enabled) return
        associate(b=>angular_input%file%blocks(symmetry_block_index))
            call profile("sparse","matrix_skip",0,symmetry_block_index,30,0,0_int64,0_int64,0_int64,0_int64, &
                0_int64,structure_bytes(angular_input%file%header,b),0_int64,0.0_real64,0_int64,0_int64,0_int64,0_int64,"")
            call profile("channel","matrix_skip",0,symmetry_block_index,0,0,0_int64,b%group_count,0_int64, &
                b%contribution_count,0_int64,b%block_end-b%sparse_offset-structure_bytes(angular_input%file%header,b), &
                0_int64,0.0_real64, &
                0_int64,0_int64,0_int64,0_int64,"ANG-CSFS")
        end associate
    end subroutine profile_indexed_matrix_skip

    subroutine profile_sparse(source, orbital, block, bytes, columns, rows, elapsed)
        character(*), intent(in) :: source
        integer, intent(in) :: orbital, block
        integer(int64), intent(in) :: bytes, columns, rows
        real(real64), intent(in), optional :: elapsed
        real(real64) :: reported_elapsed
        if (.not. logging_enabled) return
        reported_elapsed = 0.0_real64
        if (present(elapsed)) reported_elapsed = elapsed
        call profile("sparse",source,orbital,block,30,1,0_int64,0_int64,rows,0_int64,bytes,0_int64,0_int64, &
            reported_elapsed,4*(columns+rows),0_int64,0_int64,0_int64,"")
    end subroutine profile_sparse

    subroutine read_sparse(symmetry_block_index, sparse_column_ends, sparse_row_indices, source)
        integer, intent(in) :: symmetry_block_index
        integer, intent(out) :: sparse_column_ends(:), sparse_row_indices(:)
        character(*), intent(in) :: source
        integer(int64) :: sparse_column_count, sparse_entry_count
        real(real64) :: timing_start
        logical :: load_block
        load_block = angular_input%block /= symmetry_block_index
        sparse_column_count = size(sparse_column_ends,kind=int64)
        sparse_entry_count = size(sparse_row_indices,kind=int64)
        timing_start = mcp_now()
        call angular_input%select_block(symmetry_block_index)
        sparse_column_ends = angular_input%current%column_ends(2:)
        sparse_row_indices = angular_input%current%row_indices
        if (load_block) call profile_sparse(source,0,symmetry_block_index, &
            structure_bytes(angular_input%file%header,angular_input%current),sparse_column_count,sparse_entry_count, &
            mcp_now()-timing_start)
    end subroutine

end module rmcdhf_mcp_io
