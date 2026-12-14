! Validate SHA-256-bound LBL prefix columns for replay through the target's T/V sort path.
module lbl_angular_reuse
    use input_error_handling, only: fail_file_io
    use posix_services, only: open_receipt, publish_receipt
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: int32, int64, real64, error_unit
    use ieee_arithmetic, only: ieee_is_finite
    use grasp_parameters, only: orbital_index_radix
    use mcp_generation_options, only: angular_coefficient_cutoff, max_coulomb_multipole_rank, &
        diagonal_only, use_first_order_restriction
    use state_file_services, only: file_sha256, verify_block_rows, verify_block_payload
    implicit none (type, external)
    private
    public :: prefix_record, lbl_prefix_block, open_lbl_block, read_lbl_column, finish_lbl_block, save_lbl_source

    ! Each stream record has three int32 fields and one real64 value (20 bytes).
    ! Channel 30 starts a sparse row within this column. Subsequent T/V records
    ! carry that row, a packed integral label, and the signed coefficient.
    type :: prefix_record
        integer(int32) :: row, channel, label
        real(real64) :: coefficient
    end type

    type :: lbl_prefix_block
        logical :: report_visits = .false.
        integer :: unit = -1
        integer(int64) :: payload_position = 0, reused_pairs = 0, generated_pairs = 0
        integer(int64), allocatable :: offsets(:)
    end type
contains
    subroutine save_lbl_source(prefix, basis_id, indexed)
        character(*), intent(in) :: prefix, basis_id
        logical, intent(in) :: indexed
        integer :: unit, channel
        character(:), allocatable :: staging_path
        integer :: record_status
        character(512) :: record_message
        character(2) :: suffix
        character(64) :: digest
        character(:), allocatable :: path

        if (diagonal_only .or. use_first_order_restriction) then
            write(error_unit,'(a)') "LBL source requires full interaction"
            return
        end if
        call open_receipt(unit, prefix//".lbl-source", staging_path)
        write(unit, '(a)', iostat=record_status, iomsg=record_message) "GRASP-LBL-SOURCE-1", basis_id
        if (record_status /= 0) &
            call fail_file_io("Writing "//prefix//".lbl-source", record_status, record_message)
        write(unit, '(i0,1x,es24.16e3)', iostat=record_status, iomsg=record_message) orbital_index_radix, angular_coefficient_cutoff
        if (record_status /= 0) &
            call fail_file_io("Writing "//prefix//".lbl-source", record_status, record_message)
        ! Hash every serial output channel or the single indexed shard for this rank.
        do channel = 30, 32 + max_coulomb_multipole_rank
            path = prefix
            if (.not. indexed) then
                write(suffix,'(i2.2)') channel
                path = prefix//"."//suffix
            end if
            if (file_sha256(path//c_null_char, digest) /= 0) error stop "Cannot hash completed spin-angular output"
            write(unit, '(a)', iostat=record_status, iomsg=record_message) digest
            if (record_status /= 0) &
                call fail_file_io("Writing "//prefix//".lbl-source", record_status, record_message)
            if (indexed) exit
        end do
        write(unit, '(a)', iostat=record_status, iomsg=record_message) "complete"
        if (record_status /= 0) &
            call fail_file_io("Writing "//prefix//".lbl-source", record_status, record_message)
        call publish_receipt(unit, staging_path, prefix//".lbl-source")
    end subroutine

    subroutine open_lbl_block(directory, basis_id, block, rows, prefix, verify_rows)
        character(*), intent(in) :: directory, basis_id
        integer, intent(in) :: block, rows
        type(lbl_prefix_block), intent(out) :: prefix
        procedure(verify_block_rows), optional :: verify_rows
        logical :: valid
        character(16) :: number
        character(:), allocatable :: path, reason
        if (len(directory) == 0) return
        prefix%report_visits = .true.
        write(number,'(i0)') block
        path = directory//"/block-"//trim(number)
        reason = check_block_file(path, basis_id, block, rows, prefix)
        ! Validate the payload after checking the target identity, options and column directory.
        valid = verify_block_payload(path, len(reason) == 0, prefix%payload_position, prefix%offsets, 20, verify_rows)
        if (.not. valid .and. len(reason) == 0) reason = "missing or invalid block checksum"
        if (len(reason) /= 0) then
            if (prefix%unit /= -1) close(prefix%unit)
            prefix%unit = -1
            if (allocated(prefix%offsets)) deallocate(prefix%offsets)
            write(error_unit,'(a,i0,2a)') "LBL recompute block ",block,": ",reason
        end if
    end subroutine

    function check_block_file(path, basis_id, block, rows, prefix) result(reason)
        character(*), intent(in) :: path, basis_id
        integer, intent(in) :: block, rows
        type(lbl_prefix_block), intent(inout) :: prefix
        character(:), allocatable :: reason
        character(64) :: target
        character(8) :: magic
        integer :: unit, status, prefix_rows
        integer(int32) :: metadata(5)
        integer(int64) :: bytes, payload_bytes
        real(real64) :: cutoff
        reason = "target interaction options"
        if (diagonal_only .or. use_first_order_restriction) return
        reason = "incompatible block header or column directory"
        open(newunit=unit, file=path//".bin", status="old", action="read", access="stream", form="unformatted", iostat=status)
        if (status /= 0) return
        prefix%unit = unit
        read(unit,iostat=status) magic, target, metadata, cutoff
        if (status /= 0) return
        if (magic /= "GLBLPRE1" .or. target /= basis_id) return
        if (transfer(cutoff,0_int64) /= transfer(angular_coefficient_cutoff,0_int64)) return
        if (any(metadata([1,2,4,5]) /= [block, rows, orbital_index_radix, max_coulomb_multipole_rank])) return
        prefix_rows = metadata(3)
        if (prefix_rows < 0 .or. prefix_rows > rows) return
        inquire(unit=unit,size=bytes,pos=prefix%payload_position)
        if (bytes-prefix%payload_position+1 < 8_int64*(int(prefix_rows,int64)+1)) return
        allocate(prefix%offsets(0:prefix_rows),stat=status)
        if (status /= 0) return
        read(unit,iostat=status) prefix%offsets
        if (status /= 0) return
        inquire(unit=unit,pos=prefix%payload_position)
        payload_bytes = bytes - prefix%payload_position + 1
        if (mod(payload_bytes,20_int64) /= 0 .or. prefix%offsets(0) /= 0) return
        if (prefix%offsets(prefix_rows) /= payload_bytes/20) return
        ! Offsets count records. Every retained column has at least one sparse-row record.
        if (any(prefix%offsets(1:) <= prefix%offsets(:prefix_rows-1))) return
        reason = ""
    end function

    logical function read_lbl_column(prefix, column, records) result(replayed)
        type(lbl_prefix_block), intent(inout) :: prefix
        integer, intent(in) :: column
        type(prefix_record), allocatable, intent(out) :: records(:)
        integer(int64) :: column_record_count
        integer :: allocation_or_read_status, record_index, last_sparse_row_index, record_channel
        replayed = .false.
        if (.not. allocated(prefix%offsets)) return
        if (column > ubound(prefix%offsets,1)) return
        column_record_count = prefix%offsets(column)-prefix%offsets(column-1)
        if (column_record_count >= huge(record_index)) then
            write(error_unit,'(a,i0)') "LBL column exceeds sort capacity, recomputing ",column
            return
        end if
        allocate(records(column_record_count),stat=allocation_or_read_status)
        if (allocation_or_read_status == 0) read(prefix%unit,pos=prefix%payload_position+20*prefix%offsets(column-1),iostat= &
            allocation_or_read_status) records
        ! Accept the whole column only after its rows and coefficients pass validation through the diagonal.
        last_sparse_row_index = 0
        if (allocation_or_read_status == 0) then
            do record_index = 1, size(records)
                record_channel = records(record_index)%channel
                if (record_channel == 30) then
                    if (records(record_index)%row <= last_sparse_row_index .or. records(record_index)%row > column) exit
                    last_sparse_row_index = records(record_index)%row
                else
                    if (last_sparse_row_index == 0 .or. records(record_index)%row /= last_sparse_row_index .or. &
                        records(record_index)%label <= 0) exit
                    if (record_channel < 31 .or. record_channel > 32+max_coulomb_multipole_rank) exit
                    if (.not. ieee_is_finite(records(record_index)%coefficient)) exit
                end if
            end do
            replayed = record_index > size(records) .and. last_sparse_row_index == column
        end if
        if (.not. replayed) then
            write(error_unit,'(a,i0)') "Invalid or unreadable LBL column, recomputing ",column
            return
        end if
        prefix%reused_pairs = prefix%reused_pairs + column
    end function

    subroutine finish_lbl_block(prefix, block, rank)
        use terminal_output, only: report_pair_counts
        type(lbl_prefix_block), intent(inout) :: prefix
        integer, intent(in) :: block, rank
        if (prefix%unit /= -1) close(prefix%unit)
        call report_pair_counts("LBL", block, rank, prefix%reused_pairs, "regular_pair_visits", prefix%generated_pairs)
    end subroutine
end module
