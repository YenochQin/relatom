module ci_mixing_output
    use iso_fortran_env, only: real64
    use mixing_file_format, only: write_block => write_mixing_block
    use input_error_handling, only: abort_input
    use ci_profile, only: ci_timer
    implicit none (type, external)
    private
    public :: write_mixing_block
contains
    subroutine write_mixing_block(unit,block,roots,energies,coefficients,abort_handler)
        integer, intent(inout) :: unit
        integer, intent(in) :: block, roots(:)
        real(real64), intent(in) :: energies(:), coefficients(:)
        procedure(abort_input), optional :: abort_handler
        type(ci_timer) :: timer

        call timer%start(block,0)
        call write_block(unit,block,roots,energies,coefficients,abort_handler)
        call timer%mark("mix_write")
    end subroutine
end module ci_mixing_output
