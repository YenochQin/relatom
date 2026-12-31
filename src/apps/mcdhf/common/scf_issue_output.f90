module scf_issue_output
    use iso_fortran_env, only: output_unit
    use terminal_output, only: write_line
    implicit none (type, external)
    private
    public :: write_issue
contains
    subroutine write_issue(record)
        character(*), intent(in) :: record
        call write_line(output_unit,record,continuation="  ")
    end subroutine
end module scf_issue_output
