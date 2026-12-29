program binary_stream_writer_test
    use iso_fortran_env, only: int8, int32, int64, real64, output_unit
    use ieee_arithmetic, only: ieee_quiet_nan, ieee_positive_inf, ieee_value
    use binary_stream_writer, only: stream_writer, require_stream
    use radial_wavefunction_format, only: write_radial_orbital_set
    use binary_stream_codec, only: put_i64, checked_add, checked_mul, checked_align8, read_i32_at
    implicit none (type, external)
    type(stream_writer) :: out, competing
    integer(int32), allocatable :: indices(:)
    character(64) :: mode
    character(512) :: message
    integer :: i, unit, status
    integer(int64) :: length
    integer(int32) :: sample(2)
    character(:), allocatable :: path
    logical :: exists

    call get_command_argument(1,mode)
    select case (mode)
    case ("deferred")
        call out%open_staged("delayed")
        call out%append("ours")
        call out%seal_for_read(unit)
        call require_stream(out)
        inquire(file="delayed",exist=exists)
        if (exists) error stop "Seal published a staged stream"
        call out%publish()
        call require_stream(out)
        call competing%open_staged("delayed")
        call competing%append("peer")
        call competing%finish_and_publish()
        call require_stream(competing)
        read(unit,pos=1) message(:4)
        close(unit)
        if (message(:4) /= "ours") error stop "Lost sealed reader"
        call out%open_scratch()
        call out%append("temp")
        call out%seal_for_read(unit)
        call require_stream(out)
        read(unit,pos=1) message(:4)
        close(unit)
        if (message(:4) /= "temp") error stop "Lost scratch reader"
        call out%open_staged("unpublished")
        call out%append("drop")
        call out%seal_for_read(unit)
        call require_stream(out)
        path = out%staging_path()
        close(unit)
        call out%abort()
        inquire(file=path,exist=exists)
        if (exists) error stop "Abort left a sealed stream"
        stop
    case ("sibling")
        call out%open_staged("records")
        call out%append("pending pass")
        call out%flush_buffer()
        call require_stream(out)
        call competing%open_staged("sibling")
        call competing%append(ieee_value(0.0_real64,ieee_quiet_nan))
        call require_stream(competing)
        stop
    case ("full")
        open(newunit=unit,file="/dev/full",status="old",access="stream",form="unformatted", &
            action="write",iostat=status,iomsg=message)
        if (status /= 0) error stop trim(message)
        call out%attach(unit,capacity=4096)
        if (out%error%code == 0) error stop "Accepted a nonseekable device"
        if (out%error%operation /= "Attach") error stop "Wrong device diagnostic"
        inquire(unit=unit,opened=exists)
        if (.not.exists) error stop "Borrowed unit was closed"
        close(unit,iostat=status)
        write(output_unit,'(a)') "Detected full device"
        stop
    case ("borrowed")
        open(newunit=unit,file="borrowed",access="stream",form="unformatted",action="readwrite",status="new")
        call out%attach(unit)
        call out%append("unpublished payload")
        call out%flush_buffer()
        call require_stream(out)
        write(output_unit,"(a)") "borrowed"
        flush(output_unit)
        read(*,*) i
        call out%release_unit()
        if (out%error%code == 0) error stop "Undetected external truncation"
        if (out%error%operation /= "Measure stream") error stop "Wrong truncation diagnostic"
        inquire(unit=unit,opened=exists)
        if (.not.exists) error stop "Failure closed borrowed unit"
        close(unit)
        write(output_unit,"(a)") "Detected external truncation"
        stop
    case ("nonfinite-wfn")
        call write_radial_orbital_set("records",1,[1],[-1],[0.5_real64],[1],[1.0_real64], &
            reshape([ieee_value(0.0_real64,ieee_quiet_nan)],[1,1]),reshape([0.0_real64],[1,1]),[0.0_real64])
        stop
    case ("exclusive")
        call out%open_staged("winner",exclusive_target=.true.)
        call out%append("published")
        call out%finish_and_publish()
        call require_stream(out)
        stop
    case ("truncate","blocked","interrupt")
        if (mode == "blocked") then
            call out%open_staged("blocked")
        else
            call out%open_staged("records",fixed_suffix=".part")
        end if
        call out%append("unpublished payload")
        call out%flush_buffer()
        call require_stream(out)
        write(output_unit,"(a)") out%staging_path()
        flush(output_unit)
        read(*,*) i
        call out%finish_and_publish()
        call require_stream(out)
        stop
    case ("limited")
        call out%open_staged("records")
        call out%zeros(1048576_int64)
        call out%finish_and_publish()
        call require_stream(out)
        stop
    end select

    if (checked_add(huge(length),1_int64) /= -1 .or. checked_mul(huge(length),2_int64) /= -1 &
        .or. checked_align8(huge(length)) /= -1) error stop "unchecked offset"
    call out%open_staged("missing/stream")
    if (out%error%code == 0) error stop "missing parent"
    call out%open_staged("records",fixed_suffix=".part",capacity=17,sync_on_publish=.true.)
    call require_stream(out)
    call competing%open_staged("records",fixed_suffix=".part")
    if (competing%error%code == 0) error stop "conflicting lock"
    call competing%abort()
    allocate(indices(70000))
    indices = [(i,i=1,size(indices))]
    call out%append("BIN-TEST")
    call out%append(0_int64)
    call out%append(-1_int32)
    call out%append(.true.)
    call out%append(.false.)
    call out%append([1_int8,2_int8])
    call out%pad_align8()
    call out%append(1.5_real64)
    call out%append([1_int64,-2_int64])
    call out%append([0.5_real64,-4.0_real64])
    call out%append(indices)
    length = out%tell()
    call out%write_at(8_int64,put_i64(length))
    if (out%tell() /= length) error stop "backpatch cursor"
    call out%append(indices(8:2:-2))
    call out%append("DONE")
    call out%finish_and_publish()
    call require_stream(out)

    call out%open_staged("records",exclusive_target=.true.)
    call out%append("never")
    call out%finish_and_publish()
    if (out%error%code == 0) error stop "overwrote target"
    call check_cleanup()
    call out%open_staged("records",fixed_suffix=".part")
    call out%append(ieee_value(0.0_real64,ieee_quiet_nan))
    call check_cleanup()
    call out%open_staged("records")
    call out%append([ieee_value(0.0_real64,ieee_positive_inf)])
    call check_cleanup()
    call out%open_staged("records")
    call out%append("short")
    call out%write_at(1_int64,"too long")
    call check_cleanup()
    call out%open_staged("records")
    call out%append("unexpected length")
    call out%check_size(8_int64)
    call check_cleanup()
    call out%open_staged("records")
    call out%seek(huge(length)-1)
    call out%append(1_int64)
    call check_cleanup()
    call out%open_scratch(capacity=11)
    call out%append([(int(mod(i,100),int8),i=1,70000)])
    call out%check_size(70000_int64)
    call require_stream(out)
    call out%abort()
    call out%open_scratch(capacity=11)
    call out%append([7_int32,9_int32])
    call out%release_unit(unit)
    call require_stream(out)
    call read_i32_at(unit,0_int64,sample,status,message)
    if (status /= 0 .or. any(sample /= [7,9])) error stop "scratch read"
    close(unit)
contains
    subroutine check_cleanup()
        path = out%staging_path()
        if (out%error%code == 0 .or. out%handle() /= -1) error stop "failure not propagated"
        inquire(file=path,exist=exists)
        if (exists) error stop "orphan staging file"
        call out%abort()
    end subroutine
end program
