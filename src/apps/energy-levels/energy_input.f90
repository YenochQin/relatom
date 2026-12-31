! State prompts and interactive mixing file selection belong only to energy-levels.
module energy_input
    use iso_fortran_env, only: error_unit, input_unit, output_unit, iostat_end
    use calculation_state_files, only: state_name_length, mixing_input_path
    use input_error_handling, only: read_input_record
    implicit none (type, external)
    private
    public :: read_state_entry, resolve_mixing_file
contains
    ! Read a complete record before applying the destination's name limit.
    ! The energy-levels command accepts explicit paths and uses blank input or EOF to finish.
    subroutine read_state_entry(record, status)
        ! Arguments
        character(:), allocatable, intent(out) :: record
        integer, intent(out) :: status

        ! Local declarations
        character(256) :: io_message
        write(output_unit,"(A)") "Name of state:"
        flush(output_unit)
        call read_input_record(input_unit, record, status, io_message)
        if (status == 0 .or. (status == iostat_end .and. len(record) > 0)) write(output_unit,"(A)") ""
    end subroutine

    subroutine validate_state_name(name, limit, status)
        ! Arguments
        character(*), intent(in) :: name
        integer, intent(in) :: limit
        integer, intent(out) :: status

        ! Local declarations
        integer :: character_index, character_code
        status = 2
        if (len(name) == 0 .or. len(name) > limit) return
        if (scan(name, "./"//achar(92)) /= 0) return
        do character_index = 1, len(name)
            character_code = iachar(name(character_index:character_index))
            if (character_code <= 32 .or. character_code == 127) return
        end do
        status = 0
    end subroutine

    ! Accept an explicit mixing file or resolve a state to one of its existing mixing files.
    function resolve_mixing_file(entry, interactive) result(path)
        use run_report, only: terminal_report, stage_input
        ! Arguments
        character(*), intent(in) :: entry
        logical, intent(in) :: interactive
        character(:), allocatable :: path, scf_path, ci_path

        ! Local declarations
        logical :: exists, has_scf, has_ci
        integer :: suffix_start, state_validation_status, basename_start
        path = entry
        suffix_start = index(path, ".", back=.true.)
        if (suffix_start > 0) then
            select case (path(suffix_start:))
            case (".m", ".M", ".cm", ".cM", ".Cm", ".CM")
                call resolution_error("Use a .mix or .cimix mixing file: "//path)
            end select
        end if
        inquire(file=path, exist=exists)
        if (exists) return
        basename_start = scan(path, "/"//achar(92), back=.true.) + 1
        call validate_state_name(path(basename_start:), state_name_length, state_validation_status)
        if (state_validation_status /= 0) call resolution_error("Invalid state name or missing mixing file: "//entry)
        scf_path = mixing_input_path(entry, .false.)
        ci_path = mixing_input_path(entry, .true.)
        inquire(file=scf_path, exist=has_scf)
        inquire(file=ci_path, exist=has_ci)
        if (has_ci .and. has_scf) then
            if (.not. interactive) call resolution_error("Both mixing files exist: specify "//scf_path//" or "//ci_path)
            write(output_unit,"(A)") "Mixing coefficients from a CI calc.? (y/n)"
            has_ci = read_yes_no()
        end if
        if (has_scf) path = scf_path
        if (has_ci) path = ci_path
    contains
        subroutine resolution_error(message)
            character(*), intent(in) :: message
            type(terminal_report) :: report

            call report%error(stage_input, message)
            error stop 1, quiet=.true.
        end subroutine
    end function

    logical function read_yes_no()
        character :: answer
        integer :: status
        do
            flush(output_unit)
            flush(error_unit)
            read(input_unit,"(a)",iostat=status) answer
            if (status/=0) then
                if (status==iostat_end) then
                    write(error_unit,"(a)") "Error [Input] Unexpected end of input while reading a yes/no answer"
                else
                    write(error_unit,"(a,i0,a)") "Error [Input] Could not read a yes/no answer (iostat=",status,")"
                end if
                error stop 1
            end if
            write(output_unit,"(a)") ""
            select case (answer)
            case ("y","Y")
                read_yes_no = .true.
                return
            case ("n","N")
                read_yes_no = .false.
                return
            case default
                write(error_unit,"(2x,a)") "Enter y or n."
            end select
        end do
    end function
end module energy_input
