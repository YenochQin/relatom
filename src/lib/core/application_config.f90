! The suite reader validates one table and returns scalar fields, indexed entries
! and the current program's TOML settings for the terminal report.
module application_config
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: error_unit, real64
    use config_options, only: read_config_packet
    use config_file, only: config_path
    implicit none (type, external)
    private
    public :: load_config, read_config_packet, install_config, config_error
    public :: cfg_text, cfg_int, cfg_real, cfg_flag, cfg_has, cfg_item, cfg_join, cfg_reals
    public :: cfg_source
    public :: report_config, record_config
    character(:), allocatable :: application
    type :: field
        character(:), allocatable :: key, value
    end type
    type(field), allocatable :: fields(:)
    ! Final values are report-only. Never turn an omitted solver option into an explicit override.
    type(field), allocatable :: resolved(:)
    interface record_config
        module procedure record_text, record_int, record_real, record_flag, record_strings, record_reals
    end interface
    interface
        subroutine relatom_config_real(x,buffer) bind(c)
            use iso_c_binding, only: c_double, c_char
            implicit none (type, external)
            real(c_double), value :: x
            character(c_char), intent(out) :: buffer(32)
        end subroutine
    end interface
    abstract interface
        subroutine abort_config()
            implicit none (type, external)
        end subroutine
    end interface
    procedure(abort_config), pointer :: abort_parallel => null()
contains
    subroutine install_config(app,bytes,abort_handler)
        character(*), intent(in) :: app, bytes
        procedure(abort_config), optional :: abort_handler
        integer :: i, pos, n

        if (present(abort_handler)) abort_parallel => abort_handler
        application = app
        n = 0
        do i=1,len(bytes)
            if (bytes(i:i)==c_null_char) n = n+1
        end do
        allocate(fields(n/2))
        pos = 1
        do i=1,size(fields)
            call take(fields(i)%key)
            call take(fields(i)%value)
        end do
        if (.not.allocated(config_path)) return
        allocate(resolved(0))
        call record_text("toml_file",config_path)
        call record_text("conf",cfg_text("conf"))
        do i=1,size(fields)
            if (fields(i)%key=="$group") then
                resolved = [resolved,field("","")]
            else if (index(fields(i)%key,"$report.")==1) then
                call record_value(fields(i)%key(9:),fields(i)%value)
            end if
        end do
    contains
        subroutine take(value)
            character(:), allocatable, intent(out) :: value
            integer :: length
            length = index(bytes(pos:),c_null_char)-1
            value = bytes(pos:pos+length-1)
            pos = pos+length+1
        end subroutine
    end subroutine

    subroutine load_config(app)
        character(*), intent(in) :: app
        character(:), allocatable :: bytes
        logical :: check
        integer :: status

        call read_config_packet(app,.false.,bytes,status,check)
        if (status/=0) error stop 2, quiet=.true.
        if (.not.allocated(bytes)) stop 0, quiet=.true.
        call install_config(app,bytes)
        if (check) then
            call report_config()
            write(*,'(a)') "Valid "//app//" configuration for conf="//cfg_text("conf")
            stop 0, quiet=.true.
        end if
    end subroutine

    function quoted(text) result(value)
        character(*), intent(in) :: text
        character(:), allocatable :: value
        integer :: i, n

        allocate(character(2*len(text)+2) :: value)
        n = 1
        value(1:1) = '"'
        do i=1,len_trim(text)
            if (text(i:i)=='"' .or. text(i:i)==achar(92)) then
                n = n+1
                value(n:n) = achar(92)
            end if
            n = n+1
            value(n:n) = text(i:i)
        end do
        value = value(:n)//'"'
    end function

    subroutine record_value(key,value)
        character(*), intent(in) :: key,value
        integer :: i

        if (.not.allocated(config_path)) return
        do i=1,size(resolved)
            if (resolved(i)%key==key) then
                resolved(i)%value = value
                return
            end if
        end do
        resolved = [resolved,field(key,value)]
    end subroutine

    subroutine record_text(key,value)
        character(*), intent(in) :: key,value
        call record_value(key,quoted(value))
    end subroutine

    subroutine record_strings(key,values)
        character(*), intent(in) :: key,values(:)
        character(:), allocatable :: literal
        integer :: i

        literal = "["
        do i=1,size(values)
            if (i>1) literal = literal//", "
            literal = literal//quoted(values(i))
        end do
        call record_value(key,literal//"]")
    end subroutine

    subroutine record_reals(key,values)
        character(*), intent(in) :: key
        real(real64), intent(in) :: values(:)
        character(:), allocatable :: literal
        character(32) :: text
        integer :: i,n

        allocate(character(34*size(values)+2) :: literal)
        literal(1:1) = "["
        n = 1
        do i=1,size(values)
            if (i>1) then
                literal(n+1:n+2) = ", "
                n = n+2
            end if
            call relatom_config_real(values(i),text)
            literal(n+1:n+len_trim(text)) = trim(text)
            n = n+len_trim(text)
        end do
        call record_value(key,literal(:n)//"]")
    end subroutine

    subroutine record_int(key,value)
        character(*), intent(in) :: key
        integer, intent(in) :: value
        character(32) :: text

        write(text,'(i0)') value
        call record_value(key,trim(text))
    end subroutine

    subroutine record_real(key,value)
        character(*), intent(in) :: key
        real(real64), intent(in) :: value
        character(32) :: text

        call relatom_config_real(value,text)
        call record_value(key,trim(text))
    end subroutine

    subroutine record_flag(key,value)
        character(*), intent(in) :: key
        logical, intent(in) :: value
        call record_value(key,trim(merge("true ","false",value)))
    end subroutine

    ! Only the reading process (serial or rank zero) owns the original path.
    subroutine report_config()
        use iso_fortran_env, only: output_unit
        use terminal_output, only: write_line
        integer :: i, width
        logical :: new_group
        character(:), allocatable :: label

        write(output_unit,"(/,a)") "[configurations]"
        if (.not.allocated(resolved)) return
        width = 0
        do i=1,size(resolved)
            if (resolved(i)%value/="") width = max(width,len(resolved(i)%key))
        end do
        new_group = .false.
        do i=1,size(resolved)
            if (resolved(i)%key=="") new_group = .true.
            if (resolved(i)%value=="") cycle
            if (new_group) write(output_unit,"(a)") ""
            new_group = .false.
            label = "  "//resolved(i)%key//repeat(" ",width-len(resolved(i)%key))//" = "
            call write_line(output_unit,label//resolved(i)%value,repeat(" ",len(label)),field=.true.)
        end do
        flush(output_unit)
    end subroutine report_config

    subroutine config_error(key,message)
        character(*), intent(in) :: key,message
        write(error_unit,'(a)') "Error [config] conf="//cfg_text("conf")//" "//application//"."//key//": "//message
        if (associated(abort_parallel)) call abort_parallel()
        error stop 2, quiet=.true.
    end subroutine

    integer function find_key(key) result(position)
        character(*), intent(in) :: key
        integer :: i
        position = 0
        if (.not.allocated(fields)) return
        do i=1,size(fields)
            if (fields(i)%key/=key) cycle
            position = i
            return
        end do
    end function

    logical function cfg_has(key)
        character(*), intent(in) :: key
        cfg_has = find_key(key)>0
    end function

    function cfg_text(key,default) result(value)
        character(*), intent(in) :: key
        character(*), optional, intent(in) :: default
        character(:), allocatable :: value
        integer :: i
        i = find_key(key)
        if (i>0) then
            value = fields(i)%value
        else
            value = ""
            if (present(default)) value = default
        end if
    end function

    function cfg_item(key,i) result(path)
        character(*), intent(in) :: key
        integer, intent(in) :: i
        character(:), allocatable :: path
        character(16) :: number
        write(number,'(i0)') i
        path = key//"."//trim(number)
    end function

    integer function cfg_int(key,default) result(value)
        character(*), intent(in) :: key
        integer, optional, intent(in) :: default
        integer :: i
        value = 0
        if (present(default)) value = default
        i = find_key(key)
        if (i>0) read(fields(i)%value,*) value
    end function

    real(real64) function cfg_real(key,default) result(value)
        character(*), intent(in) :: key
        real(real64), optional, intent(in) :: default
        integer :: i
        value = 0.0_real64
        if (present(default)) value = default
        i = find_key(key)
        if (i>0) read(fields(i)%value,*) value
    end function

    function cfg_reals(key,n) result(values)
        character(*), intent(in) :: key
        integer, intent(in) :: n
        real(real64) :: values(n)
        integer :: i
        if (cfg_int(key)/=n) call config_error(key,"wrong number of entries")
        do i=1,n
            values(i) = cfg_real(cfg_item(key,i))
        end do
    end function

    function cfg_join(key) result(list)
        character(*), intent(in) :: key
        character(:), allocatable :: list
        integer :: i
        list = ""
        do i=1,cfg_int(key)
            if (i>1) list = list//","
            list = list//cfg_text(cfg_item(key,i))
        end do
    end function

    logical function cfg_flag(key,default) result(value)
        character(*), intent(in) :: key
        logical, optional, intent(in) :: default
        integer :: i
        value = .false.
        if (present(default)) value = default
        i = find_key(key)
        if (i>0) value = fields(i)%value=="true"
    end function

    logical function cfg_source() result(ci)
        ci = cfg_text("source")=="ci"
    end function
end module application_config
