module config_options
    use config_file, only: select_config, read_toml, usage, argument
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: error_unit
    implicit none (type, external)
    private
    public :: read_config_packet, rank_csv_path
contains
    subroutine read_config_packet(app,parallel,bytes,status,check)
        character(*), intent(in) :: app
        logical, intent(in) :: parallel
        character(:), allocatable, intent(out) :: bytes
        integer, intent(out) :: status
        logical, intent(out) :: check
        logical :: help
        integer :: next
        character(:), allocatable :: path,extra,option,value,timing,records,stats
        logical :: detail
        logical :: allowed,needs_path

        call select_config(path,check,help,next,status)
        extra = ""
        timing = ""
        records = ""
        stats = ""
        detail = .false.
        do while (next<=command_argument_count().and.status==0)
            option = argument(next)
            next = next+1
            needs_path = .false.
            select case (option)
            case ("--timings")
                allowed = app=="spin-angular".or.(app=="mcdhf".and..not.parallel)
                needs_path = .true.
            case ("--presort-records","--reuse-stats")
                allowed = app=="spin-angular".and.(option/="--reuse-stats".or..not.parallel)
                needs_path = .true.
            case ("--timing-detail")
                allowed = app=="spin-angular"
            case ("--spin-angular-verify","--spin-angular-trace")
                allowed = app=="mcdhf".and.(option=="--spin-angular-verify".or.parallel)
            case default
                allowed = .false.
            end select
            if (.not.allowed.or.index(c_null_char//extra,c_null_char//option//c_null_char)>0) then
                status = 2
                exit
            end if
            value = "true"
            if (needs_path) then
                value = argument(next)
                next = next+1
                if (value=="" .or. index(value,"-")==1) status = 2
            end if
            select case (option)
            case ("--timings")
                timing = value
            case ("--presort-records")
                records = value
            case ("--reuse-stats")
                stats = value
            case ("--timing-detail")
                detail = .true.
            end select
            extra = extra//option//c_null_char//value//c_null_char
        end do
        if (help.or.status/=0) then
            call usage(app,parallel,status)
            if (status/=0) return
            if (app=="spin-angular") then
                write(*,"(a)") "Diagnostic outputs: [--timings FILE] [--timing-detail] [--presort-records FILE]"
                if (.not.parallel) write(*,"(a)") "[--reuse-stats FILE]"
            else if (app=="mcdhf") then
                if (parallel) then
                    write(*,"(a)") "Diagnostic outputs: [--spin-angular-trace] [--spin-angular-verify]"
                else
                    write(*,"(a)") "Diagnostic outputs: [--timings FILE] [--spin-angular-verify]"
                end if
            end if
            return
        end if
        ! Reject collisions before MPI creates rank directories. Compare the
        ! actual expanded paths, including a possible input .csv suffix.
        if (parallel.and.app=="spin-angular") then
            timing = rank_csv_path(timing,"000")
            records = rank_csv_path(records,"000")
        end if
        status = 2
        if (detail.and.timing=="") then
            write(error_unit,"(a)") "--timing-detail requires --timings"
            return
        end if
        if (records/="".and.(records==timing.or.records==stats)) then
            write(error_unit,"(a)") "Presort records must use a separate filename"
            return
        end if
        if (stats/="".and.stats==timing) then
            write(error_unit,"(a)") "Reuse statistics must use a separate filename"
            return
        end if
        call read_toml(path,app//"_diag",parallel,bytes,status)
        if (status==0) bytes = bytes//extra
    end subroutine

    ! Use the same suffix and directory rules for opened files and report templates.
    function rank_csv_path(filename, rank_label) result(path)
        character(*), intent(in) :: filename, rank_label
        character(:), allocatable :: path
        integer :: last

        path = ""
        last = len(filename)
        if (last == 0) return
        if (last >= 4) then
            if (filename(last-3:) == ".csv") last = last-4
        end if
        path = filename(:last)//".rank"//rank_label//".csv"
    end function

end module config_options
