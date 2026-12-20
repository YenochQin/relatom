! Read and write indexed little-endian ASF mixing streams with one coefficient matrix per symmetry block.
module mixing_file_format
    use, intrinsic :: iso_fortran_env, only: int8, int32, int64, real64, file_storage_size, iostat_end, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_support_datatype, ieee_is_finite
    use input_error_handling, only: fail_input_io, abort_input
    implicit none (type, external)
    private
    public :: snapshot_mixing_stream
    public :: mixing_file, open_mixing_input, next_mixing_block, read_mixing_levels, read_mixing_vectors
    public :: validate_mixing_basis, assemble_mixing_block
    public :: open_mixing_stream, open_transformed_mixing_stream, write_mixing_block, close_mixing_stream

    character(8), parameter :: stream_signature = "CSF--MIX"
    character(8), parameter :: incomplete_signature = "GRMIXTMP"
    integer(int64), parameter :: header_bytes = 112, block_bytes = 48, level_bytes = 16
    integer, parameter, public :: coefficient_buffer_capacity = 131072

    type :: mixing_file
        integer :: unit = -1
        integer :: electron_count = 0, orbital_count = 0, csf_count = 0, level_count = 0, block_count = 0
        integer(int64) :: coefficient_count = 0
        character(64) :: basis_id = ""
        ! Per block: 2J, parity, CSF count, ASF count, preceding ASF count and zero-based coefficient byte offset.
        integer(int64), allocatable :: block_directory(:,:)
        integer :: current_block_index = 0, current_block_csf_count = 0, current_block_level_count = 0
    end type

    ! Each program writes one mixing stream at a time. MPI writers use this on rank zero.
    type(mixing_file), save :: output_stream
    character(:), allocatable, save :: output_path
contains
    logical function supports_stream_encoding()
        supports_stream_encoding = file_storage_size == 8 .and. ieee_support_datatype(0.0_real64) .and. &
            all(transfer(1_int32, [0_int8]) == [1_int8,0_int8,0_int8,0_int8])
    end function

    subroutine open_mixing_stream(path, unit, status)
        use atomic_calculation_state, only: electron_count
        use orbital_csf_basis, only: orbital_count
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use hamiltonian_symmetry_blocks, only: symmetry_block_count, csf_counts_by_block, eigenvector_counts_by_block
        use level_symmetry_metadata, only: packed_block_symmetries
        character(*), intent(in) :: path
        integer, intent(out) :: unit, status
        integer :: block_index, packed_symmetry_code
        integer(int64) :: preceding_level_count, coefficient_byte_offset, block_csf_count, block_level_count, &
            block_coefficient_count, total_csf_count, total_level_count

        unit = -1
        status = 1
        if (output_stream%unit /= -1 .or. symmetry_block_count < 1) return
        if (.not. supports_stream_encoding() .or. len_trim(loaded_csf_basis_id) /= 64) return
        total_csf_count = sum(int(csf_counts_by_block(1:symmetry_block_count),int64))
        total_level_count = sum(int(eigenvector_counts_by_block(:symmetry_block_count),int64))
        if (min(total_csf_count,total_level_count) < 1 .or. max(total_csf_count,total_level_count) > huge(0)) return
        if (allocated(output_stream%block_directory)) deallocate(output_stream%block_directory)
        allocate(output_stream%block_directory(6,symmetry_block_count), stat=status)
        if (status /= 0) return
        output_stream%electron_count = electron_count
        output_stream%orbital_count = orbital_count
        output_stream%basis_id = loaded_csf_basis_id
        output_stream%block_count = symmetry_block_count
        output_stream%csf_count = int(total_csf_count)
        output_stream%level_count = int(total_level_count)
        coefficient_byte_offset = header_bytes + block_bytes*symmetry_block_count + level_bytes*output_stream%level_count
        preceding_level_count = 0
        output_stream%coefficient_count = 0
        do block_index = 1, symmetry_block_count
            packed_symmetry_code = packed_block_symmetries(block_index)
            block_csf_count = csf_counts_by_block(block_index)
            block_level_count = eigenvector_counts_by_block(block_index)
            block_coefficient_count = block_csf_count*block_level_count
            if (packed_symmetry_code == 0 .or. block_csf_count < 1 .or. block_level_count < 1 .or. &
                block_level_count > block_csf_count .or. &
                block_coefficient_count > (huge(coefficient_byte_offset)-coefficient_byte_offset)/8) then
                status = 1
                return
            end if
            output_stream%block_directory(:,block_index) = [int(abs(packed_symmetry_code)-1,int64), &
                int(sign(1,packed_symmetry_code),int64), &
                block_csf_count, block_level_count, preceding_level_count, coefficient_byte_offset]
            preceding_level_count = preceding_level_count + block_level_count
            coefficient_byte_offset = coefficient_byte_offset + 8*block_coefficient_count
            output_stream%coefficient_count = output_stream%coefficient_count + block_coefficient_count
        end do
        call open_mixing_output(path, unit, status)
        if (status == 0) output_path = path
    end subroutine

    subroutine open_transformed_mixing_stream(input_file, path, unit, status)
        type(mixing_file), intent(in) :: input_file
        character(*), intent(in) :: path
        integer, intent(out) :: unit, status

        unit = -1
        status = 1
        if (output_stream%unit /= -1) return
        ! Reuse the source block layout and basis digest for the transformed coefficients.
        output_stream = input_file
        output_stream%unit = -1
        output_stream%current_block_index = 0
        call open_mixing_output(path, unit, status)
        if (status == 0) output_path = path
    end subroutine

    subroutine open_mixing_output(path, unit, status)
        character(*), intent(in) :: path
        integer, intent(out) :: unit, status
        integer :: close_status

        unit = -1
        open(newunit=unit, file=path, status="replace", action="write", access="stream", form="unformatted", iostat=status)
        if (status /= 0) return
        write(unit,iostat=status) incomplete_signature, transfer([int(output_stream%electron_count,int64), &
            int(output_stream%orbital_count,int64), int(output_stream%block_count,int64), int(output_stream%csf_count,int64), &
            int(output_stream%level_count,int64)], [0_int8]), output_stream%basis_id, transfer(output_stream%block_directory, &
                [0_int8])
        if (status == 0) flush(unit,iostat=status)
        if (status /= 0) then
            close(unit,iostat=close_status)
            unit = -1
            return
        end if
        output_stream%unit = unit
    end subroutine

    subroutine write_mixing_block(unit, block, roots, energies, coefficients, abort_handler)
        integer, intent(inout) :: unit
        integer, intent(in) :: block, roots(:)
        real(real64), intent(in) :: energies(:), coefficients(:)
        procedure(abort_input), optional :: abort_handler
        integer(int64) :: stream_position, first_coefficient_index, last_coefficient_index, written_file_bytes
        integer :: level_index, stream_io_status
        integer(int8) :: packed_level_records(16,size(roots))

        if (unit == -1 .or. unit /= output_stream%unit .or. block < 1 .or. block > output_stream%block_count) &
            call fail_mixing_output(0, "Invalid mixing output unit or block", abort_handler)
        if (block == 1 .and. output_stream%current_block_index == output_stream%block_count) then
            ! Start the new pass with an empty payload. A short rewrite must not
            ! inherit bytes from the preceding pass and satisfy the size check.
            call disconnect_mixing_output(stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot close preceding mixing pass", &
                abort_handler)
            call open_mixing_output(output_path,unit,stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot start new mixing pass", abort_handler)
            output_stream%current_block_index = 0
        end if
        if (block /= output_stream%current_block_index+1) call fail_mixing_output(0, "Out-of-order mixing block", abort_handler)
        if (size(roots) /= output_stream%block_directory(4,block) .or. size(energies) /= size(roots) .or. &
            size(coefficients,kind=int64) /= output_stream%block_directory(3,block)*output_stream%block_directory(4,block)) &
            call fail_mixing_output(0, "Mixing block dimensions differ from the directory", abort_handler)
        do level_index = 1, size(roots)
            packed_level_records(:8,level_index) = transfer(int(roots(level_index),int64), [0_int8])
            packed_level_records(9:,level_index) = transfer(energies(level_index), [0_int8])
        end do
        if (block == 1) then
            write(unit,pos=1,iostat=stream_io_status) incomplete_signature
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot begin mixing coefficient update", &
                abort_handler)
            flush(unit,iostat=stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot flush incomplete mixing signature", &
                abort_handler)
        end if
        stream_position = header_bytes + block_bytes*output_stream%block_count + level_bytes*output_stream%block_directory(5, &
            block) + 1
        write(unit,pos=stream_position,iostat=stream_io_status) packed_level_records
        if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot write ASF energies", abort_handler)
        stream_position = output_stream%block_directory(6,block) + 1
        do first_coefficient_index = 1_int64, size(coefficients,kind=int64), coefficient_buffer_capacity
            last_coefficient_index = min(first_coefficient_index+coefficient_buffer_capacity-1, size(coefficients,kind=int64))
            write(unit,pos=stream_position,iostat=stream_io_status) transfer(coefficients(first_coefficient_index: &
                last_coefficient_index), [0_int8])
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot write ASF mixing coefficients", &
                abort_handler)
            stream_position = stream_position + 8*(last_coefficient_index-first_coefficient_index+1)
        end do
        if (block == output_stream%block_count) then
            flush(unit,iostat=stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot flush mixing payload", abort_handler)
            ! Check the disconnected file's size. A runtime may report the logical
            ! position on a connected unit even if the underlying write was short.
            call disconnect_mixing_output(stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot close the mixing payload", abort_handler)
            written_file_bytes = -1_int64
            inquire(file=output_path,size=written_file_bytes,iostat=stream_io_status)
            if (stream_io_status /= 0 .or. written_file_bytes /= stream_position-1) &
                call fail_mixing_output(stream_io_status, "Incomplete mixing payload after flush", abort_handler)
            open(newunit=unit,file=output_path,status="old",action="write",access="stream",form="unformatted",iostat= &
                stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot reopen mixing payload", abort_handler)
            output_stream%unit = unit
            write(unit,pos=1,iostat=stream_io_status) stream_signature
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot finalize mixing stream", abort_handler)
            flush(unit,iostat=stream_io_status)
            if (stream_io_status /= 0) call fail_mixing_output(stream_io_status, "Cannot flush complete mixing signature", &
                abort_handler)
        end if
        output_stream%current_block_index = block
    end subroutine

    ! Copy only a closed, finalized pass. Keep the output cursor at the end
    ! of the block sequence so the next pass still truncates the live file.
    subroutine snapshot_mixing_stream(unit,path)
        integer, intent(inout) :: unit
        character(*), intent(in) :: path
        integer :: reader,writer,status,count
        integer(int64) :: remaining
        integer(int8), allocatable :: buffer(:)

        if (unit/=output_stream%unit.or.unit==-1.or.output_stream%current_block_index/=output_stream%block_count) &
            error stop "Incomplete mixing snapshot"
        call disconnect_mixing_output(status)
        if (status/=0) error stop "Cannot disconnect mixing snapshot"
        open(newunit=reader,file=output_path,status="old",access="stream",form="unformatted",action="read")
        open(newunit=writer,file=path,status="new",access="stream",form="unformatted",action="write")
        inquire(unit=reader,size=remaining)
        allocate(buffer(65536))
        do while (remaining>0)
            count = int(min(remaining,size(buffer,kind=int64)))
            read(reader) buffer(:count)
            write(writer) buffer(:count)
            remaining = remaining-count
        end do
        close(reader)
        close(writer)
        open(newunit=unit,file=output_path,status="old",access="stream",form="unformatted",action="write")
        output_stream%unit = unit
    end subroutine

    subroutine close_mixing_stream(unit, abort_handler)
        integer, intent(in) :: unit
        procedure(abort_input), optional :: abort_handler
        integer :: status

        if (unit == -1 .or. unit /= output_stream%unit) &
            call fail_mixing_output(0, "Invalid mixing output unit on close", abort_handler)
        if (output_stream%current_block_index /= output_stream%block_count) &
            call fail_mixing_output(0, "Cannot close an incomplete mixing stream", abort_handler)
        call disconnect_mixing_output(status)
        if (status /= 0) call fail_mixing_output(status, "Cannot close mixing stream", abort_handler)
        output_stream = mixing_file()
        deallocate(output_path)
    end subroutine close_mixing_stream

    subroutine disconnect_mixing_output(status)
        integer, intent(out) :: status

        close(output_stream%unit,iostat=status)
        output_stream%unit = -1
    end subroutine disconnect_mixing_output

    subroutine fail_mixing_output(status, context, abort_handler)
        integer, intent(in) :: status
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler
        integer :: close_status

        ! AOCC can deadlock when ERROR STOP retries a failed flush during global I/O cleanup.
        ! Disconnect only the active writer and preserve the original failure for the caller.
        close_status = 0
        if (output_stream%unit /= -1) call disconnect_mixing_output(close_status)
        write(error_unit,"(a,a,a,i0,a)") "Mixing output failure: ", context, " (iostat ", status, ")"
        if (allocated(output_path)) write(error_unit,"(a,a)") "Mixing output file: ", output_path
        if (close_status /= 0) write(error_unit,"(a,i0)") "Mixing output cleanup failed, iostat=", close_status
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_mixing_output

    ! Without status, a rejected stream stops the program. With status, the unit is closed,
    ! status is nonzero and message holds the same diagnostic text.
    subroutine open_mixing_input(file, path, basis_id, status, message)
        type(mixing_file), intent(out) :: file
        character(*), intent(in) :: path
        character(*), intent(in), optional :: basis_id
        integer, intent(out), optional :: status
        character(:), allocatable, intent(out), optional :: message
        integer :: failure_status, failure_unit, close_status
        character(:), allocatable :: failure

        call scan_mixing_input(file, path, basis_id, failure_status, failure_unit, failure)
        if (.not. allocated(failure)) then
            if (present(status)) status = 0
            return
        end if
        if (.not. present(status)) call fail_input_io(failure_status, failure_unit, failure)
        status = merge(failure_status, 1, failure_status /= 0)
        if (present(message)) message = failure
        if (file%unit /= -1) close(file%unit, iostat=close_status)
        file%unit = -1
    end subroutine

    ! Validate the header, block directory and stream length. A zero io_status with
    ! an allocated failure identifies a validation failure.
    subroutine scan_mixing_input(file, path, basis_id, io_status, failure_unit, failure)
        type(mixing_file), intent(inout) :: file
        character(*), intent(in) :: path
        character(*), intent(in), optional :: basis_id
        integer, intent(out) :: io_status, failure_unit
        character(:), allocatable, intent(out) :: failure
        character(8) :: file_signature
        integer :: block_index
        integer(int64) :: header_counts(5), file_size_bytes, expected_coefficient_offset, preceding_level_count, &
            preceding_csf_count, block_coefficient_count
        integer(int8) :: packed_header_counts(40)
        integer(int8), allocatable :: packed_block_directory(:)

        failure_unit = -1
        open(newunit=file%unit,file=path,status="old",action="read",access="stream",form="unformatted",iostat=io_status)
        if (io_status /= 0) then
            file%unit = -1
            failure = "cannot open mixing file: "//trim(path)
            return
        end if
        failure_unit = file%unit
        read(file%unit,iostat=io_status) file_signature
        if (io_status /= 0) then
            failure = "Cannot read mixing stream signature: "//trim(path)
            return
        end if
        if (file_signature == incomplete_signature) then
            failure = "Incomplete mixing stream"
            return
        end if
        if (file_signature /= stream_signature) then
            failure = "Expected CSF--MIX signature: "//trim(path)
            return
        end if
        if (.not. supports_stream_encoding()) then
            failure = "Mixing stream requires little-endian IEEE binary64"
            return
        end if
        read(file%unit,iostat=io_status) packed_header_counts, file%basis_id
        if (io_status /= 0) then
            failure = "Cannot read mixing stream header"
            return
        end if
        header_counts = transfer(packed_header_counts, header_counts)
        if (minval(header_counts) < 1 .or. maxval(header_counts) > huge(0) .or. header_counts(5) > header_counts(4) .or. &
            header_counts(3) > header_counts(5)) then
            failure = "Invalid mixing stream counts"
            return
        end if
        if (verify(file%basis_id,"0123456789abcdef") /= 0) then
            failure = "Invalid mixing basis digest"
            return
        end if
        if (present(basis_id)) then
            if (basis_id /= "" .and. basis_id /= file%basis_id) then
                failure = "Mixing file does not match the CSF descriptor SHA-256"
                return
            end if
        end if
        file%electron_count = int(header_counts(1))
        file%orbital_count = int(header_counts(2))
        file%block_count = int(header_counts(3))
        file%csf_count = int(header_counts(4))
        file%level_count = int(header_counts(5))
        inquire(unit=file%unit,size=file_size_bytes,iostat=io_status)
        if (io_status /= 0) then
            failure = "Cannot determine mixing stream size"
            return
        end if
        expected_coefficient_offset = header_bytes + block_bytes*header_counts(3) + level_bytes*header_counts(5)
        if (expected_coefficient_offset > file_size_bytes) then
            failure = "Truncated mixing block directory or level table"
            return
        end if
        allocate(packed_block_directory(block_bytes*header_counts(3)),file%block_directory(6,file%block_count),stat=io_status)
        if (io_status /= 0) then
            failure = "Cannot allocate the mixing block directory"
            return
        end if
        read(file%unit,iostat=io_status) packed_block_directory
        if (io_status /= 0) then
            failure = "Cannot read mixing block directory"
            return
        end if
        file%block_directory = reshape(transfer(packed_block_directory,[0_int64]),[6,file%block_count])
        preceding_level_count = 0
        preceding_csf_count = 0
        do block_index = 1, file%block_count
            associate(block_directory_entry => file%block_directory(:,block_index))
                if (block_directory_entry(1) < 0 .or. block_directory_entry(1) >= huge(0) .or. &
                    (block_directory_entry(2) /= -1 .and. block_directory_entry(2) /= 1) .or. &
                    block_directory_entry(3) < 1 .or. block_directory_entry(3) > file%csf_count-preceding_csf_count .or. &
                    block_directory_entry(4) < 1 .or. block_directory_entry(4) > min(block_directory_entry(3), &
                        file%level_count-preceding_level_count) .or. &
                    block_directory_entry(5) /= preceding_level_count .or. &
                        block_directory_entry(6) /= expected_coefficient_offset) then
                    failure = "Invalid mixing block directory entry"
                    return
                end if
                block_coefficient_count = block_directory_entry(3)*block_directory_entry(4)
                if (block_coefficient_count > (file_size_bytes-expected_coefficient_offset)/8) then
                    failure = "Truncated mixing coefficient matrix"
                    return
                end if
                preceding_csf_count = preceding_csf_count + block_directory_entry(3)
                preceding_level_count = preceding_level_count + block_directory_entry(4)
                expected_coefficient_offset = expected_coefficient_offset + 8*block_coefficient_count
                file%coefficient_count = file%coefficient_count + block_coefficient_count
            end associate
        end do
        if (expected_coefficient_offset /= file_size_bytes .or. preceding_level_count /= file%level_count .or. &
            preceding_csf_count /= file%csf_count) then
            failure = "Mixing stream totals disagree with the directory"
            return
        end if
    end subroutine scan_mixing_input

    ! Stop through the original handler when the caller supplied no status.
    subroutine reject_mixing_read(file, io_status, context, status, message)
        type(mixing_file), intent(in) :: file
        integer, intent(in) :: io_status
        character(*), intent(in) :: context
        integer, intent(out), optional :: status
        character(:), allocatable, intent(out), optional :: message

        if (.not. present(status)) call fail_input_io(io_status, file%unit, context)
        status = merge(io_status, 1, io_status /= 0)
        if (present(message)) message = context
    end subroutine reject_mixing_read

    subroutine validate_mixing_basis(file, abort_handler)
        ! The descriptor digest identifies the input basis. Also check the mixing block layout and symmetries.
        use atomic_calculation_state, only: electron_count
        use orbital_csf_basis, only: csf_count, orbital_count
        use transition_basis_blocks, only: transition_block_count, cumulative_csf_counts
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code

        type(mixing_file), intent(in) :: file
        procedure(abort_input), optional :: abort_handler

        integer :: block_index, preceding_csf_count

        if (file%electron_count /= electron_count .or. file%orbital_count /= orbital_count .or. &
            file%csf_count /= csf_count .or. file%block_count /= transition_block_count) &
            call fail_input_io(0, file%unit, "Mixing dimensions do not match the loaded CSF basis", abort_handler)
        preceding_csf_count = 0
        do block_index = 1, transition_block_count
            if (file%block_directory(3,block_index) /= cumulative_csf_counts(block_index)-preceding_csf_count) &
                call fail_input_io(0, file%unit, "Mixing block does not match the CSF partition", abort_handler)
            if (file%block_directory(1,block_index)+1 /= csf_total_j_code(preceding_csf_count+1) .or. &
                file%block_directory(2,block_index) /= csf_parity_code(preceding_csf_count+1)) &
                call fail_input_io(0, file%unit, "Mixing block J or parity does not match the CSF basis", abort_handler)
            preceding_csf_count = cumulative_csf_counts(block_index)
        end do
    end subroutine validate_mixing_basis

    subroutine next_mixing_block(file, block, csfs, levels, j_code, parity, status)
        type(mixing_file), intent(inout) :: file
        integer, intent(out) :: block, csfs, levels, j_code, parity
        integer, optional, intent(out) :: status
        integer :: io_status

        io_status = 0
        if (file%current_block_index == file%block_count) then
            io_status = iostat_end
        else
            file%current_block_index = file%current_block_index + 1
            block = file%current_block_index
            csfs = int(file%block_directory(3,block))
            levels = int(file%block_directory(4,block))
            j_code = int(file%block_directory(1,block))+1
            parity = int(file%block_directory(2,block))
        end if
        if (present(status)) then
            status = io_status
        else if (io_status /= 0) then
            call fail_input_io(io_status,file%unit,"Cannot read mixing block")
        end if
        if (io_status == 0) then
            file%current_block_csf_count = csfs
            file%current_block_level_count = levels
        end if
    end subroutine

    ! The optional status and message follow open_mixing_input. The unit stays open.
    subroutine read_mixing_levels(file, roots, shift, energies, status, message)
        type(mixing_file), intent(in) :: file
        integer, intent(out) :: roots(:)
        real(real64), intent(out) :: shift, energies(:)
        integer, intent(out), optional :: status
        character(:), allocatable, intent(out), optional :: message
        integer :: level_index, level_read_status
        integer(int64) :: level_table_position, stored_root_index
        integer(int8) :: packed_level_records(16,size(roots))

        if (present(status)) status = 0
        level_table_position = header_bytes + block_bytes*file%block_count + level_bytes*file%block_directory(5, &
            file%current_block_index)+1
        read(file%unit,pos=level_table_position,iostat=level_read_status) packed_level_records
        if (level_read_status /= 0) then
            call reject_mixing_read(file, level_read_status, "Cannot read mixing stream levels", status, message)
            return
        end if
        shift = 0.0_real64
        do level_index = 1, size(roots)
            stored_root_index = transfer(packed_level_records(:8,level_index),stored_root_index)
            if (stored_root_index < 1 .or. stored_root_index > file%current_block_csf_count) then
                call reject_mixing_read(file, 0, "Invalid ASF root index", status, message)
                return
            end if
            roots(level_index) = int(stored_root_index)
            energies(level_index) = transfer(packed_level_records(9:,level_index),shift)
        end do
        if (.not. ieee_is_finite(shift) .or. .not. all(ieee_is_finite(energies))) &
            call reject_mixing_read(file, 0, "Nonfinite ASF energy", status, message)
    end subroutine

    ! Assemble the active block after the caller has validated its level metadata.
    subroutine assemble_mixing_block(file, energies, level_j_codes, level_parities, coefficients, stride, &
        block_j_code, block_parity, block_shift, weighted_shift, contributing_csfs)
        type(mixing_file), intent(in) :: file
        real(real64), intent(inout) :: energies(:), coefficients(:), weighted_shift
        integer, intent(out) :: level_j_codes(:), level_parities(:)
        integer, intent(in) :: stride, block_j_code, block_parity
        real(real64), intent(in) :: block_shift
        integer, intent(inout) :: contributing_csfs

        level_j_codes = block_j_code
        level_parities = block_parity
        energies = energies + block_shift
        weighted_shift = weighted_shift + block_shift*file%current_block_csf_count
        contributing_csfs = contributing_csfs + file%current_block_csf_count
        call read_mixing_vectors(file, coefficients, stride)
    end subroutine assemble_mixing_block

    ! stride permits a block to be read into an existing global-CSF matrix.
    ! The optional status and message follow read_mixing_levels.
    subroutine read_mixing_vectors(file, coefficients, stride, status, message)
        type(mixing_file), intent(in) :: file
        real(real64), intent(inout) :: coefficients(:)
        integer, intent(in) :: stride
        integer, intent(out), optional :: status
        character(:), allocatable, intent(out), optional :: message
        integer :: coefficient_read_status, level_index, buffered_coefficient_count
        integer(int64) :: destination_level_offset, coefficient_stream_position, first_coefficient_index, last_coefficient_index
        integer(int8), allocatable :: packed_coefficient_bytes(:)

        if (present(status)) status = 0
        allocate(packed_coefficient_bytes(8*min(coefficient_buffer_capacity,file%current_block_csf_count)))
        coefficient_stream_position = file%block_directory(6,file%current_block_index)+1
        do level_index = 1, file%current_block_level_count
            destination_level_offset = int(level_index-1,int64)*stride
            do first_coefficient_index = 1, file%current_block_csf_count, coefficient_buffer_capacity
                last_coefficient_index = min(first_coefficient_index+coefficient_buffer_capacity-1, &
                    int(file%current_block_csf_count,int64))
                buffered_coefficient_count = int(last_coefficient_index-first_coefficient_index+1)
                read(file%unit,pos=coefficient_stream_position,iostat=coefficient_read_status) packed_coefficient_bytes &
                    (:8*buffered_coefficient_count)
                if (coefficient_read_status /= 0) then
                    call reject_mixing_read(file, coefficient_read_status, "Cannot read mixing coefficient matrix", &
                        status, message)
                    return
                end if
                coefficients(destination_level_offset+first_coefficient_index:destination_level_offset+last_coefficient_index) &
                    = transfer(packed_coefficient_bytes(:8*buffered_coefficient_count),[0.0_real64])
                coefficient_stream_position = coefficient_stream_position + 8_int64*buffered_coefficient_count
            end do
        end do
    end subroutine
end module mixing_file_format
