! Read the same sparse blocks and integral groups for the matrix and orbital equations.
module rmcdhf_mcp_io
    use iso_fortran_env, only: int64, real64
    use angular_solver_input, only: angular_input, angular_group
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_state, only: mpi_rank, mpi_process_count, mpi_wtime
    use hamiltonian_symmetry_blocks, only: csf_counts_by_block
    implicit none (type, external)
    private

    public :: read_mcp_options, start_mcp_logs, close_mcp_input
    public :: mcp_cursor, mcp_buffer, read_sparse, start_channel, &
        next_group, skip_group, read_segment, profile_channel, profile_sparse, profile_indexed_matrix_skip, profile_stage, &
        profile_cache, log_bits, log_radial_grid, mcp_epoch, verification_enabled, logging_enabled, mcp_now, ensure_buffer

    logical :: logging_enabled = .false., verification_enabled = .false.
    integer, parameter :: max_read_batch_records = 262144  ! 4 MiB of contributions per rank
    integer, protected, public :: read_batch_records = 65536  ! Default to 1 MiB per rank
    integer(int64) :: mcp_epoch = 0
    integer :: trace_unit = -1, bits_unit = -1
    character(len=*), parameter :: io_context = "spin-angular orbital potential"

    type :: mcp_cursor
        integer :: unit, block, channel
        integer(int64) :: group_index, directory_bytes
        integer(int64) :: groups_read, groups_skipped, contributions, skipped_contributions, bytes_read, bytes_skipped, &
            & largest_group_contribution_count
        type(angular_group) :: group
        integer(int64) :: payload_reads
        real(real64) :: directory_seconds, decode_seconds, payload_seconds, accumulate_seconds, radial_seconds
    end type
    type :: mcp_buffer
        integer, allocatable :: columns(:), positions(:)
        real(real64), allocatable :: values(:)
    end type
contains

    subroutine read_mcp_options()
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
                verification_enabled = .true.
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
    end subroutine read_mcp_options

    subroutine start_mcp_logs(log_file_prefix)
        character(*), intent(in) :: log_file_prefix
        integer :: open_status
        if (logging_enabled) then
            open(newunit=trace_unit,file=trim(log_file_prefix)//".io.csv",status="replace",action="write",iostat=open_status)
            if (open_status /= 0) call fail_input_io_mpi(open_status,trace_unit,"spin-angular open I/O log")
            write(trace_unit,"(A)") "phase,source,epoch,rank,orbital,block,channel,sparse_blocks,groups_read,groups_skipped,"// &
                "contributions,skipped_contributions,bytes_read,bytes_skipped,max_group,wall_seconds,structure_bytes,"// &
                "table_bytes,solver_bytes,peak_estimate_bytes,reason"
        end if
        if (verification_enabled) then
            open(newunit=bits_unit,file=trim(log_file_prefix)//".bits",status="replace",action="write",iostat=open_status)
            if (open_status /= 0) call fail_input_io_mpi(open_status,bits_unit,"spin-angular open numerical comparison log")
        end if
    end subroutine start_mcp_logs

    subroutine close_mcp_input()
        call angular_input%close()
        if (logging_enabled) close(trace_unit)
        if (verification_enabled) close(bits_unit)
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
        type(mcp_cursor), intent(in) :: cursor
        character(len=80) :: detail
        if (.not. logging_enabled) return
        write(detail,'("CSF--ANG batch_records=",I0," payload_reads=",I0)') read_batch_records,cursor%payload_reads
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
                0_int64,b%directory_offset-b%sparse_offset,0_int64,0.0_real64,0_int64,0_int64,0_int64,0_int64,"")
            call profile("channel","matrix_skip",0,symmetry_block_index,0,0,0_int64,b%group_count,0_int64, &
                b%contribution_count,0_int64,b%block_end-b%directory_offset,0_int64,0.0_real64, &
                0_int64,0_int64,0_int64,0_int64,"CSF--ANG")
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

    subroutine log_bits(phase, orbital, block, channel, label, value)
        character(*), intent(in) :: phase
        integer, intent(in) :: orbital, block, channel
        integer(int64), intent(in) :: label
        real(real64), intent(in) :: value
        if (verification_enabled) write(bits_unit,'(A,5(1X,I0),1X,Z16.16)') phase,mcp_epoch,orbital,block,channel,label, &
            transfer(value,0_int64)
    end subroutine log_bits

    subroutine log_radial_grid(phase, orbital, grid_point_count)
        use scf_radial_potentials, only: orbital_y_potential, large_exchange_source, small_exchange_source
        character(*), intent(in) :: phase
        integer, intent(in) :: orbital, grid_point_count
        integer :: radial_grid_index
        if (.not. verification_enabled) return
        do radial_grid_index = 1, grid_point_count
            call log_bits(phase,orbital,0,1,int(radial_grid_index,int64),orbital_y_potential(radial_grid_index))
            call log_bits(phase,orbital,0,2,int(radial_grid_index,int64),large_exchange_source(radial_grid_index))
            call log_bits(phase,orbital,0,3,int(radial_grid_index,int64),small_exchange_source(radial_grid_index))
        end do
    end subroutine log_radial_grid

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
        if (load_block) call profile_sparse(source,0,symmetry_block_index,angular_input%current%directory_offset- &
            angular_input%current%sparse_offset,sparse_column_count,sparse_entry_count,mcp_now()-timing_start)
    end subroutine

    subroutine start_channel(cursor, block, channel)
        type(mcp_cursor), intent(out) :: cursor
        integer, intent(in) :: block, channel
        real(real64) :: started
        logical :: load_block
        load_block = angular_input%block /= block
        started = mcp_now()
        call angular_input%select_block(block)
        cursor%unit = angular_input%file%unit
        cursor%block = block
        cursor%channel = channel
        cursor%group_index = 0
        cursor%payload_reads = 0
        cursor%groups_read = 0
        cursor%groups_skipped = 0
        cursor%contributions = 0
        cursor%skipped_contributions = 0
        cursor%directory_bytes = 0
        if (load_block) then
            call profile_sparse("contraction",0,block,angular_input%current%directory_offset- &
                angular_input%current%sparse_offset,angular_input%current%local_columns,angular_input%current%sparse_positions)
        end if
        cursor%directory_bytes = angular_input%unreported_directory_bytes
        angular_input%unreported_directory_bytes = 0
        cursor%bytes_read = cursor%directory_bytes
        cursor%bytes_skipped = 0
        cursor%largest_group_contribution_count = 0
        cursor%directory_seconds = mcp_now()-started
        cursor%decode_seconds = 0
        cursor%payload_seconds = 0
        cursor%accumulate_seconds = 0
        cursor%radial_seconds = 0
    end subroutine

    logical function next_group(cursor) result(found)
        type(mcp_cursor), intent(inout) :: cursor
        found = angular_input%get_group(cursor%channel,cursor%group_index,cursor%group)
        if (found) cursor%largest_group_contribution_count = max(cursor%largest_group_contribution_count,cursor%group%count)
    end function

    subroutine skip_group(cursor)
        type(mcp_cursor), intent(inout) :: cursor
        cursor%groups_skipped = cursor%groups_skipped + 1
        cursor%skipped_contributions = cursor%skipped_contributions + cursor%group%count
        cursor%bytes_skipped = cursor%bytes_skipped + 12*cursor%group%count
    end subroutine

    subroutine ensure_buffer(buffer, required_contribution_capacity, allocation_status)
        type(mcp_buffer), intent(inout) :: buffer
        integer, intent(in) :: required_contribution_capacity
        integer, intent(out) :: allocation_status
        allocation_status = 0
        if (allocated(buffer%values)) then
            if (required_contribution_capacity <= size(buffer%values)) return
            deallocate(buffer%columns,buffer%positions,buffer%values)
        end if
        allocate(buffer%columns(required_contribution_capacity),buffer%positions(required_contribution_capacity), &
            & buffer%values(required_contribution_capacity),stat=allocation_status)
    end subroutine ensure_buffer

    subroutine read_segment(cursor, buffer, first_contribution_index, segment_contribution_count, column_ends)
        type(mcp_cursor), intent(inout) :: cursor
        type(mcp_buffer), intent(inout) :: buffer
        integer(int64), intent(in) :: first_contribution_index
        integer, intent(in) :: segment_contribution_count, column_ends(0:)
        integer :: allocation_status, block_csf_count, contribution_index, csf_column_index, rank_local_column_index, &
            & sparse_matrix_entry_index
        real(real64) :: timing_start
        call ensure_buffer(buffer,segment_contribution_count,allocation_status)
        if (allocation_status /= 0) call fail_input_io_mpi(allocation_status,cursor%unit,io_context// &
            & " allocate contribution buffer")
        timing_start = mcp_now()
        cursor%payload_reads = cursor%payload_reads-angular_input%reads
        cursor%bytes_read = cursor%bytes_read-angular_input%payload_bytes
        call angular_input%read_values(cursor%group%offset+first_contribution_index-1, &
            buffer%positions(:segment_contribution_count),buffer%values(:segment_contribution_count), &
            buffer%columns(:segment_contribution_count))
        cursor%payload_reads = cursor%payload_reads+angular_input%reads
        cursor%bytes_read = cursor%bytes_read+angular_input%payload_bytes
        cursor%payload_seconds = cursor%payload_seconds + (mcp_now() - timing_start)
        block_csf_count = csf_counts_by_block(cursor%block)
        do contribution_index = 1, segment_contribution_count
            csf_column_index = buffer%columns(contribution_index)
            sparse_matrix_entry_index = buffer%positions(contribution_index)
            if (csf_column_index <= mpi_rank .or. csf_column_index > block_csf_count) &
                call fail_input_io_mpi(0,cursor%unit,io_context//" contribution index outside rank block")
            if (mod(csf_column_index-1,mpi_process_count) /= mpi_rank) &
                call fail_input_io_mpi(0,cursor%unit,io_context//" contribution column owned by another rank")
            rank_local_column_index = (csf_column_index-1)/mpi_process_count + 1
            if (sparse_matrix_entry_index <= column_ends(rank_local_column_index-1) .or. &
                & sparse_matrix_entry_index > column_ends(rank_local_column_index)) &
                call fail_input_io_mpi(0,cursor%unit,io_context//" contribution position outside its sparse column")
        end do
        if (first_contribution_index == 1) cursor%groups_read = cursor%groups_read + 1
        cursor%contributions = cursor%contributions + segment_contribution_count
    end subroutine read_segment
end module rmcdhf_mcp_io
