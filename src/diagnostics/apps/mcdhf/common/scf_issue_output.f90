module scf_issue_output
    use iso_fortran_env, only: output_unit
    use terminal_output, only: write_line
    use scf_detail, only: detailed_scf
    implicit none (type, external)
    private
    public :: write_issue
contains
    subroutine write_issue(record)
        character(*), intent(in) :: record
        if (detailed_scf) then
            write(output_unit,"(a)") record
        else
            call write_line(output_unit,record,continuation="  ")
        end if
    end subroutine
end module scf_issue_output
