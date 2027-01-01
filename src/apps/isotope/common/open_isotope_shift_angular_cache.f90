! ISO-1AN2 and ISO-2AN2 are independent, little-endian streams. See design-0034.
module open_isotope_shift_angular_cache_interface
    use iso_fortran_env, only: int32, int64, real64, error_unit, output_unit, iostat_end
    use angular_screening, only: angular_identity
    use posix_services, only: check_target
    use iso_c_binding, only: c_null_char
    use binary_stream_codec, only: put_i64, check_native_input
    use binary_stream_writer, only: stream_writer, stream_error
    use ieee_arithmetic, only: ieee_is_finite
    use csf_descriptor_reader, only: loaded_csf_basis_id
    use numeric_constants, only: matrix_element_screening_cutoff => property_cutoff
    use grasp_parameters, only: orbital_index_radix, max_orbitals
    use orbital_csf_basis, only: csf_count, orbital_count
    implicit none (type, external)
    private
    integer, public :: one_body_cache_unit = -1, two_body_cache_unit = -1
    public :: published_cache_path
    public :: open_isotope_shift_angular_cache, reopen_angular_cache, create_angular_cache, finish_angular_cache
    public :: write_one_body_pair, write_sms_term, next_one_body_pair, next_sms_term, set_cache_abort_handler

    character(*), parameter :: suffix(2) = [".isotope.one-body.angular.cache", ".isotope.two-body.angular.cache"]
    character(8), parameter :: magic(2) = ["ISO-1AN2","ISO-2AN2"]
    character(8), parameter :: description(2) = ["One-body","Two-body"]
    integer(int64), parameter :: head_bytes = 104 + 8*size(angular_identity), tail_bytes = 24

    type :: cache_cursor
        integer(int64) :: pairs = 0, terms = 0
        integer :: column = 0, row = 0
    end type
    type :: cache_stream
        logical :: published = .false.
        type(cache_cursor) :: cursor
        integer(int64) :: footer(3) = 0
        character(:), allocatable :: path
        type(stream_writer) :: output
    end type
    ! As with the two application units, at most one stream per operator is open.
    type(cache_stream), save :: streams(2)
    abstract interface
        subroutine abort_handler()
            implicit none (type, external)
        end subroutine
    end interface
    procedure(abort_handler), pointer :: abort_cache => null()

contains
    subroutine set_cache_abort_handler(handler)
        procedure(abort_handler) :: handler
        abort_cache => handler
    end subroutine

    subroutine fail_cache(op, message)
        integer, intent(in) :: op
        character(*), intent(in) :: message
        call streams(op)%output%abort()
        write(error_unit,'(a)') trim(message)//": "//streams(op)%path
        if (associated(abort_cache)) call abort_cache()
        error stop 1
    end subroutine

    subroutine initialize_stream(name, op)
        character(*), intent(in) :: name
        integer, intent(in) :: op
        streams(op)%published = .false.
        streams(op)%path = trim(name)//suffix(op)
        streams(op)%cursor = cache_cursor()
    end subroutine

    function identity(op) result(fields)
        integer, intent(in) :: op
        integer(int32) :: fields(4)
        fields = [op, csf_count, orbital_count, orbital_index_radix]
    end function

    logical function valid_header(unit,op,status) result(valid)
        integer, intent(in) :: unit,op
        integer, intent(out) :: status
        character(8) :: signature
        character(64) :: basis
        type(stream_error) :: error
        integer(int32) :: fields(4)
        integer(int64) :: cutoff,footer_start,bytes,rules(size(angular_identity))
        valid = .false.
        call check_native_input(unit,error)
        if (error%code /= 0) call fail_cache(op,error%message)
        inquire(unit=unit,size=bytes,iostat=status)
        if (status /= 0) return
        read(unit,pos=1,iostat=status) signature,basis,fields,cutoff,rules,footer_start
        if (status /= 0) return
        if (any(rules /= angular_identity)) return
        valid = signature == magic(op) .and. footer_start == bytes-tail_bytes .and. all(fields == identity(op)) .and. &
            basis == loaded_csf_basis_id .and. cutoff == transfer(matrix_element_screening_cutoff,0_int64)
    end function

    logical function valid_layout(unit,op,status) result(valid)
        integer, intent(in) :: unit,op
        integer, intent(out) :: status
        integer(int64) :: bytes, payload, pairs, terms
        valid = .false.
        if (.not. valid_header(unit,op,status)) return
        inquire(unit=unit,size=bytes,iostat=status)
        if (status /= 0) return
        if (bytes < head_bytes + tail_bytes) return
        read(unit,pos=bytes-tail_bytes+1,iostat=status) streams(op)%footer
        if (status /= 0) return
        pairs = streams(op)%footer(1)
        terms = streams(op)%footer(2)
        if (pairs < 0 .or. terms < 0 .or. streams(op)%footer(3) /= bytes) return
        payload = bytes - head_bytes - tail_bytes
        if (op == 1) then
            if (pairs > payload/16 .or. terms < pairs) return
            payload = payload - pairs*16
            valid = mod(payload,16_int64) == 0 .and. terms == payload/16
        else
            valid = pairs <= terms .and. mod(payload,32_int64) == 0 .and. terms == payload/32
        end if
        if (valid) read(unit,pos=head_bytes+1,iostat=status)
        valid = valid .and. status == 0
    end function

    logical function accept_pair(op,column,row,n) result(valid)
        integer, intent(in) :: op,column,row,n
        valid = .false.
        if (column < 1 .or. column > row .or. row > csf_count) return
        if (n < 0 .or. n > min(orbital_count,max_orbitals)) return
        associate (cur => streams(op)%cursor)
            if (column < cur%column) return
            if (column == cur%column .and. row < cur%row) return
            if (column /= cur%column .or. row /= cur%row) then
                cur%pairs = cur%pairs + 1
            else if (op == 1) then
                ! Each nonempty one-body pair has exactly one header.
                return
            end if
            cur%column = column
            cur%row = row
            cur%terms = cur%terms + n
        end associate
        valid = .true.
    end function

    logical function valid_orbitals(indices)
        integer, intent(in) :: indices(:)
        valid_orbitals = all(indices >= 1 .and. indices <= orbital_count .and. indices < orbital_index_radix)
    end function

    ! The probe and the actual readers use the same bounded decoders.
    logical function read_pair(unit,column,row,n,weights,bra,ket,status) result(valid)
        integer, intent(in) :: unit
        integer, intent(out) :: column,row,n,bra(:),ket(:),status
        real(real64), intent(out) :: weights(:)
        integer(int64) :: count
        valid = .false.
        read(unit,iostat=status) column,row,count
        if (status /= 0) return
        if (count < 1 .or. count > size(weights)) return
        n = int(count)
        if (.not. accept_pair(1,column,row,n)) return
        if (streams(1)%cursor%terms > streams(1)%footer(2)) return
        if (n > min(size(weights),size(bra),size(ket))) return
        read(unit,iostat=status) weights(:n),bra(:n),ket(:n)
        if (status /= 0) return
        valid = valid_orbitals(bra(:n)) .and. valid_orbitals(ket(:n)) .and. all(ieee_is_finite(weights(:n)))
    end function

    logical function read_sms(unit,column,row,weight,a,b,c,d,status) result(valid)
        integer, intent(in) :: unit
        integer, intent(out) :: column,row,a,b,c,d,status
        real(real64), intent(out) :: weight
        valid = .false.
        read(unit,iostat=status) column,row,weight,a,c,b,d
        if (status /= 0) return
        if (.not. accept_pair(2,column,row,1)) return
        valid = valid_orbitals([a,c,b,d]) .and. ieee_is_finite(weight)
    end function

    logical function has_record(op)
        integer, intent(in) :: op
        if (op == 1) then
            has_record = streams(op)%cursor%pairs < streams(op)%footer(1)
        else
            has_record = streams(op)%cursor%terms < streams(op)%footer(2)
        end if
    end function

    logical function complete(unit,op,status) result(valid)
        integer, intent(in) :: unit,op
        integer, intent(out) :: status
        integer(int64) :: footer(3),bytes,pos
        valid = .false.
        inquire(unit=unit,size=bytes,pos=pos,iostat=status)
        if (status /= 0) return
        if (pos-1 /= bytes-tail_bytes) return
        read(unit,iostat=status) footer
        if (status /= 0) return
        valid = all(footer == streams(op)%footer) .and. &
            all(footer == [streams(op)%cursor%pairs,streams(op)%cursor%terms,bytes])
    end function

    logical function valid_payload(unit,op,status) result(valid)
        integer, intent(in) :: unit,op
        integer, intent(out) :: status
        integer :: column,row,n,bra(max_orbitals),ket(max_orbitals),a,b,c,d
        real(real64) :: weights(max_orbitals),weight
        valid = .false.
        do while (has_record(op))
            if (op == 1) then
                if (.not. read_pair(unit,column,row,n,weights,bra,ket,status)) return
            else
                if (.not. read_sms(unit,column,row,weight,a,b,c,d,status)) return
            end if
        end do
        if (.not. complete(unit,op,status)) return
        streams(op)%cursor = cache_cursor()
        read(unit,pos=head_bytes+1,iostat=status)
        valid = status == 0
    end function

    subroutine open_isotope_shift_angular_cache(name,available,op,status,unit)
        character(*), intent(in) :: name
        logical, intent(out) :: available
        integer, intent(in) :: op
        integer, intent(out) :: status,unit
        logical :: exists
        integer :: close_status

        available = .false.
        unit = -1
        status = 1
        if (op < 1 .or. op > 2) return
        call initialize_stream(name,op)
        inquire(file=streams(op)%path,exist=exists,iostat=status)
        if (status /= 0) return
        if (.not. exists) then
            ! Some runtimes report a directory as a missing file.
            status = check_target(streams(op)%path//c_null_char)
            if (status /= 0) return
            write(output_unit,*) description(op)//" angular file not available"
            return
        end if
        open(newunit=unit,file=streams(op)%path,status="old",action="read",access="stream",form="unformatted",iostat=status)
        if (status /= 0) return
        available = valid_layout(unit,op,status)
        if (available) available = valid_payload(unit,op,status)
        if (available) then
            write(output_unit,*) description(op)//" angular file available"
            return
        end if
        if (status == iostat_end) status = 0
        close(unit,iostat=close_status)
        if (status == 0) status = close_status
        unit = -1
        if (status == 0) write(error_unit,*) "Angular file incomplete or incompatible: ",streams(op)%path
    end subroutine

    subroutine reopen_angular_cache(name,op,unit)
        character(*), intent(in) :: name
        integer, intent(in) :: op
        integer, intent(out) :: unit
        integer :: status
        call initialize_stream(name,op)
        open(newunit=unit,file=streams(op)%path,status="old",action="read",access="stream",form="unformatted",iostat=status)
        if (status /= 0) call fail_cache(op,"Cannot reopen angular cache")
        if (.not. valid_layout(unit,op,status)) call fail_cache(op,"Incompatible angular cache after probe")
    end subroutine

    logical function next_one_body_pair(unit,column,row,n,weights,bra,ket) result(found)
        integer, intent(in) :: unit
        integer, intent(out) :: column,row,n,bra(:),ket(:)
        real(real64), intent(out) :: weights(:)
        integer :: status
        found = has_record(1)
        if (found) then
            if (.not. read_pair(unit,column,row,n,weights,bra,ket,status)) call fail_cache(1,"Invalid one-body pair")
        else
            if (.not. complete(unit,1,status)) call fail_cache(1,"Incomplete one-body cache")
        end if
    end function

    logical function next_sms_term(unit,column,row,weight,a,b,c,d) result(found)
        integer, intent(in) :: unit
        integer, intent(out) :: column,row,a,b,c,d
        real(real64), intent(out) :: weight
        integer :: status
        found = has_record(2)
        if (found) then
            if (.not. read_sms(unit,column,row,weight,a,b,c,d,status)) call fail_cache(2,"Invalid SMS term")
        else
            if (.not. complete(unit,2,status)) call fail_cache(2,"Incomplete SMS cache")
        end if
    end function

    subroutine create_angular_cache(name,op,unit)
        character(*), intent(in) :: name
        integer, intent(in) :: op
        integer, intent(out) :: unit
        call initialize_stream(name,op)
        associate(out => streams(op)%output)
            call out%open_staged(streams(op)%path)
            unit = out%handle()
            call out%append(magic(op))
            call out%append(loaded_csf_basis_id)
            call out%append(identity(op))
            call out%append(matrix_element_screening_cutoff)
            call out%append(angular_identity)
            call out%append(0_int64)
            call check_writer(op,unit)
        end associate
    end subroutine

    subroutine check_writer(op,unit)
        integer, intent(in) :: op,unit
        associate(out => streams(op)%output)
            if (out%error%code /= 0) call fail_cache(op,"Failed to write angular cache: "// &
                out%error%operation//" "//out%error%message)
            if (out%handle() /= unit) call fail_cache(op,"Wrong angular cache unit")
        end associate
    end subroutine

    subroutine write_one_body_pair(unit,column,row,weights,bra,ket)
        integer, intent(in) :: unit,column,row,bra(:),ket(:)
        real(real64), intent(in) :: weights(:)
        integer :: n
        n = size(weights)
        if (size(bra) /= n .or. size(ket) /= n) call fail_cache(1,"Invalid angular cache array lengths")
        ! Zero pairs contribute nothing. Ownership is computed from the absolute
        ! column number, so omitting them does not shift MPI group assignment.
        if (n == 0) return
        if (.not.accept_pair(1,column,row,n)) call fail_cache(1,"Invalid one-body angular cache pair")
        if (.not.valid_orbitals(bra) .or. .not.valid_orbitals(ket)) call fail_cache(1,"Invalid angular cache orbital")
        associate(out => streams(1)%output)
            call out%append([column,row])
            call out%append(int(n,int64))
            call out%append(weights)
            call out%append(bra)
            call out%append(ket)
            call check_writer(1,unit)
        end associate
    end subroutine

    subroutine write_sms_term(unit,column,row,weight,a,b,c,d)
        integer, intent(in) :: unit,column,row,a,b,c,d
        real(real64), intent(in) :: weight
        if (.not.accept_pair(2,column,row,1)) call fail_cache(2,"Invalid SMS angular cache pair")
        if (.not.valid_orbitals([a,b,c,d])) call fail_cache(2,"Invalid SMS angular cache orbital")
        associate(out => streams(2)%output)
            call out%append([column,row])
            call out%append(weight)
            ! The two on-disk orbital pairs are (a,c) and (b,d).
            call out%append([a,c,b,d])
            call check_writer(2,unit)
        end associate
    end subroutine

    subroutine finish_angular_cache(unit,op)
        integer, intent(in) :: unit,op
        integer :: status
        integer(int64) :: bytes
        associate(out => streams(op)%output)
            call check_writer(op,unit)
            bytes = out%tell()+tail_bytes
            call out%append([streams(op)%cursor%pairs,streams(op)%cursor%terms,bytes])
            call out%write_at(head_bytes-8,put_i64(bytes-tail_bytes))
            call out%check_size(bytes)
            call check_writer(op,unit)
            if (.not.valid_layout(unit,op,status)) call fail_cache(op,"Invalid staged angular cache")
            call out%finish_and_publish()
            call check_writer(op,-1)
            streams(op)%published = .true.
        end associate
    end subroutine

    function published_cache_path(op) result(path)
        integer, intent(in) :: op
        character(:), allocatable :: path

        path = ""
        if (streams(op)%published) path = streams(op)%path
    end function
end module open_isotope_shift_angular_cache_interface
